"""Only strategy flags differ; all scheduling/input/output settings are shared."""
def variants():
    return [
        ('direct',['--kernel','read','--aggregate','off','--probe','linear']),
        ('shared',['--kernel','read','--aggregate','shared','--probe','linear']),
        ('double_hash',['--kernel','read','--aggregate','off','--probe','double']),
        ('warp',['--kernel','warp','--aggregate','off','--probe','linear']),
        ('supermer',['--kernel','supermer','--aggregate','off','--probe','linear']),
        ('supermer_shared',['--kernel','supermer','--aggregate','shared','--probe','linear']),
        ('sort_rle',['--kernel','sort','--aggregate','off','--probe','linear']),
    ]
