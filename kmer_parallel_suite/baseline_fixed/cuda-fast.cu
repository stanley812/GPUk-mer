#include <cuda_runtime.h>
#include <string.h>
#include <cuda.h>
#include <cuda_fp16.h>

#include <stdio.h>
#include <stdint.h>
#include <zlib.h>
#include <stdlib.h>
#include <time.h>
#include <math.h>
#include <fcntl.h>
#include <limits.h>

#define CHECK_CUDA(x) do { cudaError_t e=(x); if(e!=cudaSuccess) { fprintf(stderr,"CUDA error: %s\n",cudaGetErrorString(e)); exit(1); } } while(0)

typedef struct __ReadSeqList {
	char* sequence;
	unsigned int length;
	struct __ReadSeqList* next;
} ReadSeqList;

typedef struct HashTable {
	unsigned int bits;
	unsigned int count;
    int overflow;
	unsigned int read_count;
	unsigned int read_length;
	unsigned long long int *keys;
    unsigned int *values;
} HashTable;


HashTable* HashTable_init(unsigned int bits, unsigned int read_count, unsigned int read_length){
    HashTable *ht;
    ht = (HashTable*)calloc(1, sizeof(HashTable));

	ht->read_count = read_count;
	ht->read_length = read_length;
	ht->bits = bits;
	ht->count = 0;

    return ht;
}


void HashTable_destory(HashTable *ht) {
	if (!ht) return;
	free(ht);
}


__device__ const unsigned char seq_nt4_table[256] = { // translate ACGT to 0123
	0, 1, 2, 3,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 0, 4, 1,  4, 4, 4, 2,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  3, 3, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 0, 4, 1,  4, 4, 4, 2,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  3, 3, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4
};

// funcion para calcular un hash de 64 bits
__device__ unsigned int hash_uint64(unsigned long long int key) {

	key = ~key + (key << 21);
	key = key ^ key >> 24;
	key = (key + (key << 3)) + (key << 8);
	key = key ^ key >> 14;
	key = (key + (key << 2)) + (key << 4);
	key = key ^ key >> 28;
	key = key + (key << 31);
	return (unsigned int)key;
}


__device__ unsigned int h2b(unsigned int hash, unsigned int bits) {
    return hash * 2654435769U >> (32 - bits);
}

__device__ void hash_insert(HashTable *ht, unsigned long long int kmer) {

	unsigned int iKey, last;
	bool end = false;

    iKey = last = h2b(hash_uint64(kmer), ht->bits);

	while (true)
	{
		unsigned long long int prev = atomicCAS(&(ht->keys[iKey]), 0ULL, kmer + 1ULL);

		if (prev == 0ULL || prev == kmer + 1ULL) {
			atomicAdd(&(ht->values[iKey]), 1U);
			return;
		}

		if(end) { atomicExch(&ht->overflow,1); return; }

		// Collition: Open addressing
		iKey = (iKey + 1U) & ((1U << ht->bits) - 1);

		// loop back
		end = (iKey == last);

	}

}

// insert k-mers in $seq to hash table $ht
__global__ void kernel_count_seq_kmers(HashTable *ht, int k, char *d_reads)
{
	unsigned int tid = blockIdx.x * blockDim.x + threadIdx.x;
	if(tid < ht->read_count) {
        unsigned int i, l;
		unsigned int len = ht->read_length;
        unsigned long long int x[2], mask = (1ULL<<k*2) - 1, shift = (k - 1) * 2;

		for (i = l = 0, x[0] = x[1] = 0; i < len; ++i) {
			int c = seq_nt4_table[(unsigned char)d_reads[(tid*len)+i]];
			if (c < 4) { // not an "N" base
				x[0] = (x[0] << 2 | c) & mask;                  // forward strand
				x[1] = x[1] >> 2 | (unsigned long long int)(3 - c) << shift;  // reverse strand
				if (++l >= k) { // we find a k-mer

					unsigned long long int kmer = x[0] < x[1]? x[0] : x[1];
					hash_insert(ht, kmer); // only add one strand!
				}
			} else l = 0, x[0] = x[1] = 0; // if there is an "N", restart
		}
    }
}

__global__ void kernel_print_hist(const HashTable *ht, unsigned int *cnt_d)
{
	unsigned int tid = blockIdx.x * blockDim.x + threadIdx.x;
	unsigned int pos;

	if(tid < (1U << ht->bits)) {
		if (ht->values[tid] > 0) {
			pos = ht->values[tid] < 256U ? ht->values[tid] : 255;
			atomicAdd(&(cnt_d[pos]), 1U);
		}
	}
}

static int count_file(const char *fn, int k, unsigned int p)
{
	HashTable *ht;
    unsigned int i;
    unsigned int capacity = 1U << p;
    unsigned int cnt[256];
    unsigned int read_count = 0;
    unsigned int read_length = 0;
    unsigned int fullength = 0;
    char *reads; 

    // variables para cuda
	HashTable *ht_d;
	char *reads_d;
	unsigned int *cnt_d;
    unsigned long long int *keys_d;
    unsigned int *values_d;


    

    FILE * fp;
    char * line = NULL;
    size_t len = 0;
    ssize_t read;

    fp = fopen(fn, "r");
    if (fp == NULL) exit(EXIT_FAILURE);

   
	ReadSeqList *current, *head;
	head = current = NULL;

    while ((read = getline(&line, &len, fp)) != -1) {

        read_count++;
        line[strcspn(line, "\n")] = 0;

		ReadSeqList *node = (ReadSeqList*)malloc(sizeof(ReadSeqList));
        node->sequence = (char*)malloc(strlen(line)+1);
        strcpy(node->sequence, line);
        node->length = strlen(line);
        node->next = NULL;

        fullength += strlen(line);

        if(head == NULL){
            current = head = node;
        } else {
            current = current->next = node;
        }


    }

    fclose(fp);
    if (line) free(line);

    if(!head) { fprintf(stderr,"empty input unsupported by baseline\n"); exit(1); }
    read_length = head->length;
    for(current=head;current;current=current->next) if(current->length!=read_length) { fprintf(stderr,"original CUDA baseline requires equal read lengths\n"); exit(1); }

    // almacenar los caracteres en una array 1D
    reads = (char*)malloc(read_length * read_count * sizeof(char)); 
	for(i=0, current = head; current; current=current->next){
        memcpy(reads + (i * read_length), current->sequence, read_length);
        i++;
    }
   

    if (!head) { fprintf(stderr,"empty input unsupported by baseline\n"); exit(1); }
    // inicializar hashtable
	ht = HashTable_init(p, read_count, read_length);

    
    printf("read count: %d\t read length: %d\t avg. length: %d\n", read_count, read_length, fullength/read_count);
   
	// allocate memory in device
	CHECK_CUDA(cudaMalloc((void **)&ht_d, sizeof(HashTable)));
	CHECK_CUDA(cudaMalloc((void **)&reads_d, read_length * read_count * sizeof(char)));
   	CHECK_CUDA(cudaMalloc((void **)&keys_d, capacity * sizeof(unsigned long long int)));
	CHECK_CUDA(cudaMalloc((void **)&values_d, capacity * sizeof(unsigned int)));
	CHECK_CUDA(cudaMalloc((void **)&cnt_d, 256 * sizeof(unsigned int)));

    // initialize values
   	CHECK_CUDA(cudaMemset(keys_d, 0ULL, capacity * sizeof(unsigned long long int)));
	CHECK_CUDA(cudaMemset(values_d, 0, capacity * sizeof(unsigned int)));
	CHECK_CUDA(cudaMemset(cnt_d, 0, 256 * sizeof(unsigned int)));

    
	// copy data to device
    ht->keys = keys_d;
    ht->values = values_d;

	CHECK_CUDA(cudaMemcpy(ht_d, ht, sizeof(HashTable), cudaMemcpyHostToDevice));
    CHECK_CUDA(cudaMemcpy(reads_d, reads, read_length * read_count * sizeof (char), cudaMemcpyHostToDevice));


    // invocar kernels
    unsigned int thr = 1024;

	
	kernel_count_seq_kmers<<<ceil(read_count/(float)thr), thr>>>(ht_d, k, reads_d);
    CHECK_CUDA(cudaDeviceSynchronize());


	kernel_print_hist<<<ceil(capacity/(float)thr), thr>>>(ht_d, cnt_d);
    CHECK_CUDA(cudaDeviceSynchronize());


    // copy data from device
	CHECK_CUDA(cudaMemcpy(ht, ht_d, sizeof(HashTable), cudaMemcpyDeviceToHost));
	ht->keys=(unsigned long long*)malloc(capacity*sizeof(unsigned long long));
    ht->values=(unsigned int*)malloc(capacity*sizeof(unsigned int));
    CHECK_CUDA(cudaMemcpy(ht->keys, keys_d, capacity * sizeof(unsigned long long int), cudaMemcpyDeviceToHost));
	CHECK_CUDA(cudaMemcpy(ht->values, values_d, capacity * sizeof(unsigned int), cudaMemcpyDeviceToHost));
	CHECK_CUDA(cudaMemcpy(cnt, cnt_d, 256 * sizeof(unsigned int), cudaMemcpyDeviceToHost));



    printf("read count: %d\t read length: %d\t avg. length: %d\n", read_count, read_length, fullength/read_count);
    printf("COUNT: %d\n\n", ht->count);

    if(ht->overflow) { fprintf(stderr,"hash table full\n"); exit(1); }

    const char *dump_path=getenv("DUMP_COUNTS");
    if(dump_path) {
        FILE *df=fopen(dump_path,"w"); if(!df) exit(1);
        for(unsigned int z=0;z<(1U<<ht->bits);z++) if(ht->values[z])
            fprintf(df,"%llu\t%u\n",ht->keys[z] - 1ULL,ht->values[z]);
        fclose(df);
    }

    // print histogram
	for (i = 1; i < 256; ++i)
		printf("%d\t%d\n", i, cnt[i]);


	// limpieza
    CHECK_CUDA(cudaFree(reads_d));
	CHECK_CUDA(cudaFree(ht_d));
	CHECK_CUDA(cudaFree(cnt_d));
	CHECK_CUDA(cudaFree(keys_d));
	CHECK_CUDA(cudaFree(values_d));

	// limpieza
	for(current = head; current; ){
        ReadSeqList *next = current->next;
        free(current->sequence); free(current); current = next;
    }

    free(ht->keys); free(ht->values);
    free(reads);
	HashTable_destory(ht);
    return 0;
}


int main(int argc, char *argv[])
{
	int k = 31;
    unsigned int p = 27;

    if (argc != 4) { fprintf(stderr, "Usage: counter k bits reads.txt\n"); return 1; }
    k = (int)strtol(argv[1], NULL, 10);
    p = (unsigned int)strtol(argv[2], NULL, 10);
	if(k<1 || k>31 || p<4 || p>30) return 1;
	count_file(argv[3], k, p);

	return 0;
}
