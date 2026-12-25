import argparse,json,gzip
from pathlib import Path
import torch
from rdkit import RDLogger
from rnn_inference import load_generator,generate
ROOT=Path(__file__).resolve().parent
def main():
    a=argparse.ArgumentParser();a.add_argument('--shard',type=int,required=True);args=a.parse_args()
    torch.set_num_threads(2);RDLogger.DisableLog('rdApp.error')
    shard=args.shard;assert 0<=shard<20
    seed=[2026,2027,2028][shard%3]
    model=load_generator(ROOT/'dyramo_outputs'/f'D2_{seed}.pt')
    out=ROOT/'million_outputs';out.mkdir(exist_ok=True)
    seen=set();tot={k:0 for k in ['requested','unfinished','invalid','duplicates','unique_valid']}
    for b in range(100):
        pairs,stats=generate(model,count=500,max_length=200,temperature=.8,seed=100000+shard*100+b)
        for k,v in stats.items():tot[k]+=v
        seen.update(s for _,s in pairs)
    tot['shard_unique']=len(seen);tot['shard']=shard;tot['checkpoint_seed']=seed
    with gzip.open(out/f'shard_{shard:02d}.smi.gz','wt') as f:
        for s in sorted(seen):f.write(s+'\n')
    (out/f'shard_{shard:02d}.json').write_text(json.dumps(tot))
    print('AUDIT '+json.dumps(tot))
if __name__=='__main__':main()
