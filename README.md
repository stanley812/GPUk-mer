# kmer_parallel_suite

K-mer counting 的平行化實驗套件，分別比較 **CPU 平行計數、GPU 平行計數、CPU–GPU 重疊執行**。每組都保留原始程式修正版作為 baseline，並提供獨立正確性檢查、測資產生工具及效能測量腳本。

## 1. 快速開始

以下指令皆在專案根目錄 `kmer_parallel_suite` 執行。

```bash
unzip kmer_parallel_suite.zip
cd kmer_parallel_suite

# 產生 300 萬筆、每筆 150 bp 的等長重複測資
python3 scripts/generate.py \
  --out data/repetitive_3m_150bp.txt \
  --reads 3000000 --length 150 \
  --kind repetitive --templates 4096 --seed 42

# 一次執行三組：編譯 → 正確性檢查 → 完整測資比對 → 效能測試
run -c 8 -- bash scripts/run_suite.sh all data/repetitive_3m_150bp.txt
```

若已經有先前的測資，可以直接使用：

```bash
run -c 8 -- bash scripts/run_suite.sh all \
  ../kmer_optimized/data/repetitive_3m_150bp.txt
```

`all` 預設共 29 個設定，每個設定正式測量 5 次，另外還有驗證與暖身，因此執行時間會比只測 GPU 長。也可以分組執行，見第 5 節。

## 2. 環境需求與編譯

- Linux、GNU Make、C/C++ 編譯器，支援 C++17 與 pthreads。
- Python 3，腳本只使用標準函式庫，不需要額外安裝 Python 套件。
- GPU 組與 CPU–GPU 組需要 NVIDIA GPU、相容的驅動程式與 CUDA Toolkit；CUB 由 CUDA Toolkit 提供。
- `sort` 命令，用於效能測試前的完整 key–count 比對。
- `run` 是學校叢集的工作啟動工具，一般 Linux 電腦可省略 `run -c 8 --`，直接執行後面的命令。

學校 `login01` 可用於編譯；GPU 程式需透過 `run` 在有 GPU 的計算節點執行。

```bash
# 僅編譯 CPU 程式與原始 CPU baseline，不需要 CUDA
make cpu

# 編譯 GPU 程式與原始 CUDA baseline
make counting

# 編譯全部
make all
```

產出的執行檔：

| 執行檔 | 用途 |
|---|---|
| `kmer_cpu` | CPU 的 atomic、local、sharded 三種方法 |
| `kmer_counting` | 七種 GPU counting 方法，以及 serial／pipeline 執行模式 |
| `baseline_fixed/kc-c1-fast` | 原始 CPU 修正版 |
| `baseline_fixed/cuda-fast` | 原始 CUDA 修正版 |

可指定 GPU architecture；變更編譯旗標時使用 `-B` 強制重新編譯：

```bash
make -B counting NVCCFLAGS='-O3 -std=c++17 -Xcompiler=-pthread -arch=sm_120'
```

請依實際 GPU 和 Toolkit 支援選擇 architecture。也可透過 `GPU_ARCH` 傳給一鍵腳本；若已有舊執行檔，應先依上述方式重建。

## 3. 輸入格式與 K-mer 定義

輸入為**每行一筆 read 的純文字檔**，例如：

```text
ACGTACGTACGT
AAAAACCCCCGG
ACGTNACGTACG
```

- 不是 FASTA／FASTQ parser，也不包含 gzip 解壓縮；使用真實資料前，需先轉成每行一筆 read。
- 支援 A/C/G/T 大小寫；U 視為 T。
- N 或其他非 ACGTU 字元會中斷連續有效序列，跨越該字元的 k-mer 不計數。
- 不跨 read 邊界形成 k-mer。
- 使用 canonical k-mer：正向序列與 reverse complement 取較小的 2-bit key；A/C/G/T 對應 0/1/2/3。
- 支援 `k=1..31`，預設 `k=31`。
- 新版程式使用 64-bit key 與 count。Histogram 的最後一格代表出現次數 ≥255，但完整 count 本身不截斷成 255。

長度為 L、且全部為有效鹼基的 read，會產生 `max(0, L-k+1)` 個 k-mer 出現次數。例如 300 萬筆 ×150 bp、k=31，共有 3.6 億個出現次數；這不是不同 key 的數量。

**完整 baseline 比較的限制：** 原始 CUDA 修正版需要非空、等長 reads；因此 `run_suite.sh` 的 GPU／hybrid／all 組請使用符合此條件的資料。新版程式可處理變長資料，但腳本不會替換原始 baseline 來避開限制。原始 baseline 的 count 為 32-bit，單一 key 次數也須在其表示範圍內。

## 4. 如何產生 Test Data

### 4.1 產生器參數

```bash
python3 scripts/generate.py --help
```

| 參數 | 意義 | 產生器預設值 |
|---|---|---:|
| `--out` | 輸出路徑；不存在的父目錄會自動建立 | 必填 |
| `--reads` | read 筆數 | 200000 |
| `--length` | 等長模式的 read 長度；variable 模式的長度參數 | 150 |
| `--kind` | `repetitive`、`random`、`variable` | repetitive |
| `--templates` | repetitive 模式的模板數 | 4096 |
| `--seed` | 固定亂數種子，方便重現 | 42 |

產生器會以寫入模式開啟 `--out`；請使用不同檔名保存不同實驗測資，避免覆寫。相同參數與種子可重現相同資料。

| 類型 | 產生方式 | 適合用途 |
|---|---|---|
| `repetitive` | 先產生模板，再重複抽取模板作為 reads | 比較重複 key、atomic 競爭、局部合併的效果 |
| `random` | 每筆 read 獨立隨機產生 A/C/G/T | 比較較多 distinct keys 的情況；建議先用小資料 |
| `variable` | 每筆長度在 35 到 `2 × --length` 間隨機選取 | 新版程式的變長 read 測試；不適用原始 CUDA baseline 比較 |

`variable` 請讓 `--length >=18`。產生器僅產生 A/C/G/T；N、大小寫、U、空輸入等邊界情況由驗證腳本另外測試。不同長度資料會同時改變 distinct keys、hash 負載等特性，不能只依總 bp 數推定難度相同。

### 4.2 小型測資：先確認流程

```bash
python3 scripts/generate.py \
  --out data/repetitive_10k_150bp.txt \
  --reads 10000 --length 150 \
  --kind repetitive --templates 128 --seed 42

run -c 8 -- bash scripts/run_suite.sh cpu data/repetitive_10k_150bp.txt
```

### 4.3 先前使用的等長重複測資

```bash
# 30 萬筆 ×150 bp，約 45.3 MB（含換行，十進位）
python3 scripts/generate.py \
  --out data/repetitive_300k_150bp.txt \
  --reads 300000 --length 150 --kind repetitive --templates 4096 --seed 42

# 300 萬筆 ×150 bp，約 453 MB
python3 scripts/generate.py \
  --out data/repetitive_3m_150bp.txt \
  --reads 3000000 --length 150 --kind repetitive --templates 4096 --seed 42

# 45 萬筆 ×1000 bp，約 450.45 MB
python3 scripts/generate.py \
  --out data/repetitive_450k_1000bp.txt \
  --reads 450000 --length 1000 --kind repetitive --templates 4096 --seed 42

# 100 筆 ×100 萬 bp，約 100 MB
python3 scripts/generate.py \
  --out data/repetitive_100_1Mbp.txt \
  --reads 100 --length 1000000 --kind repetitive --templates 4 --seed 42
```

**百萬 bp 長 reads 請明確設定較小的 `--templates`，例如 4。** 產生器會先建立模板，預設 4096 個百萬 bp 模板會占用大量記憶體。現行產生器在 random／variable 模式也會先配置模板，所以長 read 測試也應設定較小模板數。

本套件的 direct kernel 每個 GPU thread 處理一筆 read；少量超長 reads 可能無法充分利用 GPU。本套件未加入先前獨立的 tile／自動 hybrid counting 版本。

### 4.4 隨機與變長資料

```bash
# 小型等長 random，可用完整 baseline 比較
python3 scripts/generate.py \
  --out data/random_10k_150bp.txt \
  --reads 10000 --length 150 --kind random --templates 16 --seed 42

# 變長資料：供新版程式個別執行
python3 scripts/generate.py \
  --out data/variable_10k.txt \
  --reads 10000 --length 500 --kind variable --templates 16 --seed 42

make cpu
run -c 8 -- ./kmer_cpu --input data/variable_10k.txt \
  --k 31 --bits 24 --threads 4 --method atomic
```

大型 random 資料可能產生非常多 distinct keys，使 table full。請先用小資料評估容量，勿直接套用重複資料的容量假設。

## 5. 如何跑 Test 與 Benchmark

正確性驗證和效能測試是兩件事：驗證比對完整計數；benchmark 才產生時間與加速比。

### 5.1 只跑正確性測試

CPU 測試：

```bash
make cpu
run -c 8 -- python3 scripts/verify_cpu_methods.py
run -c 8 -- python3 scripts/verify_baselines.py
```

預期分別通過 293 項 CPU 方法檢查與 8 項原始 CPU baseline 檢查。

GPU 及共同 helper 測試：

```bash
make counting

# CPU 端演算法參考檢查：不代表 CUDA 已執行
python3 scripts/test_algorithms.py
python3 scripts/verify_sort.py --cpu-only

# 真正在 GPU 上執行七種 counting 方法及 serial/pipeline 配置
run -c 8 -- python3 scripts/verify_counting.py

# 原始 CPU 與 CUDA baseline 的獨立參考檢查
run -c 8 -- python3 scripts/verify_baselines.py --gpu
```

| 腳本 | 檢查內容 | 預期檢查數 |
|---|---|---:|
| `verify_cpu_methods.py` | 三種 CPU 方法、不同 threads、完整 key–count／histogram／totals、錯誤拒絕 | 293 |
| `verify_baselines.py` | 原始 CPU baseline | 8 |
| `test_algorithms.py` | CPU 執行 packing／warp range／minimizer helpers，與獨立參考比較 | 444 |
| `verify_sort.py --cpu-only` | CPU layout／sort／RLE 參考 | 24 |
| `verify_counting.py` | CUDA 七種策略、serial/pipeline、不同 buffers／streams、完整結果與錯誤處理 | 231 |
| `verify_baselines.py --gpu` | 原始 CPU 與 CUDA baseline；包含 CPU 檢查，不是額外 16 項 GPU-only 檢查 | 16 |

驗證涵蓋 k=1/3/15/31、空資料、N/U/大小寫、CRLF、無結尾換行與邊界等情況；不同腳本的實際範圍不同。完整 key–count 比對比僅比較 histogram 更嚴格。

你已提供的叢集執行紀錄顯示上述主要測試均通過。`results/validation/status.json` 保留套件建置時的本地驗證紀錄，其中「本地未執行 CUDA」不代表你後來在叢集的 GPU 測試未通過。

### 5.2 分組或一次執行效能測試

```bash
# CPU 三種方法
run -c 8 -- bash scripts/run_suite.sh cpu data/repetitive_3m_150bp.txt

# GPU 七種 counting 方法，關閉 CPU–GPU 重疊
run -c 8 -- bash scripts/run_suite.sh gpu data/repetitive_3m_150bp.txt

# CPU–GPU 重疊與 readers／streams／buffers 實驗
run -c 8 -- bash scripts/run_suite.sh hybrid data/repetitive_3m_150bp.txt

# 三組一起跑，分開存結果
run -c 8 -- bash scripts/run_suite.sh all data/repetitive_3m_150bp.txt
```

腳本依序執行：

1. 編譯必要程式。
2. 執行正確性測試；任何失敗就停止。
3. 對完整實驗測資 dump key–count，排序並比較 SHA256。
4. 每個設定暖身一次。
5. 隨機排列設定順序，正式測量 5 輪。
6. 輸出中位數、標準差、加速比及環境紀錄。

`cpu` 組不需要 GPU；`gpu`／`hybrid`／`all` 也會先跑 CPU 驗證。若只指定組別、不指定輸入，例如 `bash scripts/run_suite.sh cpu`，會在預設檔案不存在時建立 300k×150bp 合成重複資料。這個 300k 是一鍵腳本的預設值，與產生器單獨執行時預設的 200k 不同。

可指定尚不存在的結果根目錄：

```bash
run -c 8 -- bash scripts/run_suite.sh all \
  data/repetitive_3m_150bp.txt results/experiment_3m_k31
```

結果寫入該目錄下的 `cpu/`、`gpu/`、`hybrid/`。只跑其中一組時也會建立對應子目錄。重新實驗請換新結果目錄，既有結果不覆蓋。

## 6. 不同方法介紹

### 6.1 CPU 平行方法

所有 CPU 方法使用 pthreads 按檔案位元組區段分配工作，對齊 read 邊界，由 CPU 完成讀行、產生 canonical k-mer 與 counting。

| 方法 | 實作 | 可能優點 | 額外成本／限制 |
|---|---|---|---|
| `atomic` | 所有 threads 共用固定容量 hash table；CAS 插入、fetch_add 累加 | 沒有局部合併流程 | 熱門 key、碰撞可能增加 atomic 競爭 |
| `local` | 每 thread 用自己的 unordered_map 計數，達局部 key 上限或結束時合併到共用 atomic 表 | 同一局部表內的重複 key 可合併成一次全域更新 | 額外 hash、局部記憶體、merge 與 clear 成本；不保證比較快 |
| `sharded` | 按 hash 將固定容量表分片，每片一個 mutex | 不同 shards 可同時更新，降低單一鎖的競爭 | 每次更新仍需鎖；熱門 shard 有競爭，且可能先於整表填滿 |

每種方法測試 1、2、4、8 threads，名稱如 `atomic_t8`、`local_t4`。改 thread 數是 scaling 實驗，不是新的計數演算法。

local 預設每 thread 最多累積 65536 個局部 unique keys；不是每個 thread 都配置一張完整全域表。sharded 最多分 256 片，總 hash 格數仍相同，但 mutex、unordered_map 等額外記憶體不同。

```bash
run -c 8 -- ./kmer_cpu --input data/repetitive_3m_150bp.txt \
  --k 31 --bits 24 --threads 4 --method local --local-keys 65536
```

### 6.2 GPU 平行方法

GPU 組固定單一 CPU reader，使用 `--mode serial`。這裡 serial 指 CPU 準備和 GPU 處理**不重疊**，不代表 GPU 只用一個 thread。各新方法共用 batch runtime、ASCII 輸入、compact 摘要與 eager scheduler；由一鍵腳本執行時固定 1 stream、2 個配置 buffers，實際逐批只使用 slot 0。

| 名稱 | GPU counting 方法 | 研究重點 |
|---|---|---|
| `direct` | 每 thread 一 read，linear probing，全域 atomic 計數 | 新版 GPU 控制組 |
| `shared` | block 內先用 shared-memory hash 局部累計，再更新全域表；局部表飽和時 fallback | 局部合併是否足以抵銷額外成本 |
| `double_hash` | 碰撞後用第二個 hash 決定探查步長 | 探查方式對碰撞與記憶體存取的影響 |
| `warp` | 一個 warp 分工一筆 read 的 k-mer 起點 | read 內平行工作分配 |
| `supermer` | 以 minimizer 建立 super-k-mer、分桶，再計數 | 分桶與工作局部性，以及前處理成本 |
| `supermer_shared` | supermer 分桶結合 shared-memory 局部累計 | 兩種方法結合是否有額外收益 |
| `sort_rle` | 產生 key → CUB radix sort → RLE → 以累計次數 merge 全域表 | 減少全域更新次數能否抵銷排序成本 |

supermer 不代表取消所有 atomic；sort/RLE 也不保證比較快。各策略專用 workspace、初始化、CPU metadata、傳輸與前處理都計入端到端時間。

個別執行 shared 方法：

```bash
run -c 8 -- ./kmer_counting --input data/repetitive_3m_150bp.txt \
  --k 31 --bits 24 --threads 1 --mode serial \
  --streams 1 --buffers 2 --result compact --encoding ascii \
  --kernel read --aggregate shared --probe linear
```

七種方法的實際 flags 定義在 `scripts/counting_variants.py`。

### 6.3 CPU–GPU 平行方法

這組固定相同的 direct counting，CPU 讀取並整理下一批時，GPU 計數前面的批次；沒有將同一份 counting 工作拆給 CPU 和 GPU 共同計數。

| 設定 | CPU readers | Streams | Buffers | 比較目的 |
|---|---:|---:|---:|---|
| `no_overlap_t1_s1_b2` | 1 | 1 | 2 | 不重疊的控制組 |
| `pipeline_t1_s1_b2` | 1 | 1 | 2 | 只加入 CPU–GPU 重疊 |
| `pipeline_t2_s1_b2` | 2 | 1 | 2 | 增加 CPU readers |
| `pipeline_t4_s1_b2` | 4 | 1 | 2 | 進一步增加 readers，slots 仍只有 2 個 |
| `pipeline_t4_s2_b2` | 4 | 2 | 2 | 固定 buffers，比較增加 stream |
| `pipeline_t4_s2_b4` | 4 | 2 | 4 | 固定 streams，比較增加 buffers |
| `pipeline_t4_s2_b8` | 4 | 2 | 8 | 進一步增加 queue 深度 |

`t/s/b` 是 CPU readers／CUDA streams／batch buffers，並非 GPU thread 數。

實作用 pinned memory、cudaMemcpyAsync、streams、events 以及有界 producer–consumer queue。CPU 取得 free buffer 並填入序列／offset／length；dispatcher 提交 GPU 工作，end event 完成後才釋放 buffer，避免覆寫尚未使用完的資料。

多 streams 不保證更快，buffers 也不是越多越好；實際重疊需受 GPU 資源、傳輸與工作量影響。增加 reader 數同時會改變檔案分割與 batch 邊界，不能把差異全部當成純解析加速。

## 7. Baseline、結果與計時區間

### 7.1 哪個是 baseline？

| 實驗組 | 原始 baseline | 分析方法效果的控制組 |
|---|---|---|
| CPU | `fixed_original_cpu` | `atomic_t1`；另提供各方法對自身 t1 的 scaling |
| GPU | `fixed_original_cuda` | `direct` |
| CPU–GPU | `fixed_original_cuda` | `no_overlap_t1_s1_b2` |

baseline 原始碼位於 `baseline_fixed/`，來源 commit 紀錄在 `COMMIT.txt`。它們保留原有讀檔、資料結構與摘要成本；新版與 baseline 都使用相同輸入、k 和 hash 格數，但 baseline 是 32-bit count、新版是 64-bit count，因此不能宣稱總記憶體位元組數完全相同。

不同組是分開的實驗，原始 CUDA 時間可能不同。請使用同一組、同一輪的 baseline 計算加速比，不要混用歷史時間。

### 7.2 輸出檔案

預設結果位於 `results/suite_日期_時間/組別/`：

| 檔案 | 內容 |
|---|---|
| `summary.csv` | 各設定的中位數、標準差、最小／最大值、加速比與吞吐量 |
| `runs.jsonl` | 每次正式測量的完整 JSON、命令、trial 和程序時間 |
| `environment.json` | 主機、GPU、編譯器、參數、輸入與原始碼 SHA256 |

| 欄位 | 意義 |
|---|---|
| `median_s` | 完整程序執行時間的中位數，主要效能指標 |
| `stdev_s` | 正式測量時間的標準差 |
| `speedup_vs_baseline` | 原始 baseline 中位數 ÷ 該設定中位數 |
| `speedup_vs_control` | 同組控制組中位數 ÷ 該設定中位數 |
| `speedup_vs_method_t1` | CPU 該方法單 thread 時間 ÷ 該方法目前時間 |
| `baseline`／`control` | 明確記錄加速比使用的分母設定 |
| `valid_Mkmers_s` | 有效 k-mer 出現次數 ÷ 端到端時間，單位百萬個／秒 |
| `setup_s_median` | 初始化與配置時間 |
| `kernel_sum_ms_median` | 各 batch GPU 計算區間 event duration 加總，包含策略前處理 |
| `emit/sort/rle/merge_sum_ms_median` | sort 策略的各 GPU 階段累計時間 |
| `finalize_s_median` | 計數後摘要等最後整理時間 |
| `merge_cpu_sum_s_median` | CPU local 方法各 thread 合併時間加總 |

CPU local 的合併時間可跨 threads 重疊；GPU events 也可跨 streams 重疊，因此 duration 加總不等於 wall time，也不能將所有欄位直接相加當總耗時。

### 7.3 計時包含什麼？

主要時間由 Python 在啟動子程序前開始、子程序完全結束後停止，包含：程序啟動、CUDA 初始化、記憶體配置、讀檔／parsing、batch 整理、H2D、GPU 前處理與 counting、摘要與必要 D2H、資源清理和結束。

不包含編譯、產生測資、正確性驗證及完整 key–count dump。原始 CPU 自己列印的 `CPU time` 也不是這裡採用的比較時間。

測試前已讀取資料並暖身，所以是 warm page cache 條件，不代表冷硬碟讀取效能。各設定在每一輪隨機排序，降低固定執行順序造成的偏差。

例如某方法對原始 CUDA 為 1.6×、對 direct 為 1.18×，前者是整體實作改善，後者才是同設定下 counting 策略的額外收益。只差零點幾個百分比時，應搭配標準差判斷，不能直接宣稱穩定加速。

## 8. 自訂實驗參數

### 8.1 一鍵腳本的環境變數

| 變數 | 預設值 | 用途 |
|---|---:|---|
| `K` | 31 | k-mer 長度 |
| `BITS` | 24 | hash 格數為 2^BITS |
| `BATCH_BYTES` | 4194304 | 單 batch 序列容量，4 MiB |
| `REPEATS` | 5 | 正式測量輪數，至少 5 |
| `GPU_ARCH` | 不指定 | 傳給 nvcc 的 architecture |

```bash
# 將 k 改為 15，測量 7 輪
run -c 8 -- env K=15 REPEATS=7 \
  bash scripts/run_suite.sh all data/repetitive_3m_150bp.txt

# 整組增加 hash 容量及 batch 容量
run -c 8 -- env BITS=25 BATCH_BYTES=8388608 \
  bash scripts/run_suite.sh gpu data/repetitive_450k_1000bp.txt
```

`run_suite.sh` 的 GPU 組明確傳入 1 stream、2 buffers；hybrid 組按第 6.3 節的固定實驗表執行。不要用未支援的 `STREAMS`／`BUFFERS` 環境變數以為已改變這些設定。

### 8.2 直接使用 benchmark 腳本

直接呼叫前，請先編譯、完成相應驗證；benchmark 自身仍會做完整實驗測資的跨版本 key–count 比對。

```bash
# CPU：只測 1、4、8 threads，調整 local 容量
run -c 8 -- python3 scripts/benchmark_suite.py \
  --group cpu --input data/repetitive_3m_150bp.txt \
  --out results/custom_cpu \
  --cpu-threads 1 4 8 --local-keys 262144 --k 31 --bits 24

# GPU：七種方法一起使用 2 streams、4 buffers，仍不重疊 CPU 準備
run -c 8 -- python3 scripts/benchmark_suite.py \
  --group gpu --input data/repetitive_3m_150bp.txt \
  --out results/custom_gpu \
  --streams 2 --buffers 4 --batch-bytes 4194304

# 只印出命令，不執行、不建立結果目錄
python3 scripts/benchmark_suite.py \
  --group hybrid --input data/repetitive_3m_150bp.txt \
  --out results/preview --print-commands
```

CPU thread 列表必須包含 1，且不要重複。直接呼叫 benchmark 的 `--streams/--buffers` 預設是 2/4，與一鍵腳本 GPU 組明確指定的 1/2 不同；確認設定請使用 `--print-commands`。hybrid 組使用固定表，這兩個 flags 不會覆寫其各列配置。

## 9. 常見問題

| 狀況 | 處理方式 |
|---|---|
| `CUDA driver version is insufficient...`，或 login01 無法執行 GPU | 先用 `run -c 8 -- nvidia-smi` 檢查計算節點；GPU 執行不要留在 login01 |
| `hash table full` | distinct keys 超過表可容納範圍；增加 BITS 後整組重跑，或先縮小 random 測資 |
| `hash table full in shard` | sharded 的某片先滿；即使全表尚有空位也可能發生，需增加容量或調整實驗資料 |
| `read larger than --batch-bytes` | 單筆 read 超過 batch 容量；整組增加 BATCH_BYTES |
| `original CUDA baseline requires equal read lengths` | 此組含原始 baseline，請改用非空等長資料；變長資料用新版程式個別測試 |
| 結果目錄已存在 | 換新的輸出根目錄；程式刻意保留舊結果 |
| CUDA 記憶體不足 | 減少 batch、buffers 或表容量，但注意 table full；比較方法時應整組維持相同設定 |
| local／shared／sort 比 direct 慢 | 可能是額外資料結構、同步、排序或合併成本超過收益；正確性通過不代表一定加速 |
| 增加 streams 反而變慢 | 可能增加競爭與排程成本；保留結果，搭配 GPU 階段時間與變異分析 |
| nvcc 舊 architecture 或 unused variable 警告 | 與編譯失敗不同；應以編譯返回值、後續測試是否通過判定，勿只靠警告推定程式錯誤 |

`BITS=24` 的新版全域表約 256 MiB，`BITS=25` 約 512 MiB，還要加上方法 workspace、batch buffers、CPU local maps 等。不要只依序列檔案大小決定容量。

## 10. 專案檔案

| 路徑 | 內容 |
|---|---|
| `src/cpu_parallel.cpp` | 三種 CPU 計數方法 |
| `src/common.hpp` | CPU 輸入、canonical k-mer、pthread helpers |
| `src/counting/gpu_sort.cu` | 統一 GPU runtime，serial／pipeline 與七種 counting 策略 |
| `src/counting/kernels_v2.cuh` | direct／shared／warp／supermer 等 kernels |
| `src/counting/sort_kernels.cuh` | sort key 產生、CUB 與 merge kernels |
| `src/counting/algorithms_v2.hpp` | encoding、minimizer、range 等共用 helpers |
| `baseline_fixed/` | 原始 CPU／CUDA 修正版與來源 commit |
| `scripts/generate.py` | 合成測資產生器 |
| `scripts/run_suite.sh` | 分組或一次編譯、驗證與 benchmark |
| `scripts/benchmark_suite.py` | 設定表、preflight、隨機順序計時與摘要 |
| `scripts/counting_variants.py` | 七種 GPU 策略的 flags |
| `scripts/verify_*.py`、`test_algorithms.py` | 正確性驗證 |
| `tests/` | CPU 參考 probe 的 C++ 原始碼 |
| `results/validation/` | 套件建置時的本地驗證紀錄 |
