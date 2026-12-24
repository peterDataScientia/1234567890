"""Train a character-level CDK SMILES GRU from scratch; select by validation loss."""
from pathlib import Path
import json, random, hashlib
import numpy as np
import pandas as pd
import torch
from torch import nn
from torch.utils.data import DataLoader
from rnn_inference import SMILESRNN, load_generator

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data" / "prepared"
OUT = ROOT / "training_outputs"
SEED = 2026

def main():
    random.seed(SEED)
    np.random.seed(SEED)
    torch.manual_seed(SEED)
    torch.set_num_threads(2)
    torch.use_deterministic_algorithms(True)
    train = pd.read_csv(DATA / "generator_train.csv").SMILES.tolist()
    val = pd.read_csv(DATA / "generator_validation.csv").SMILES.tolist()
    assert train and val and not set(train) & set(val)
    chars = set("".join(train))
    if chars & set("^$_"):
        raise ValueError("Reserved token collision")
    vocab = ["_", "^", "$"] + sorted(chars)
    ids = {c:i for i,c in enumerate(vocab)}
    unknown = sorted(set("".join(val)) - chars)
    if unknown:
        raise ValueError(f"Validation tokens absent from training: {unknown}")
    def collate(batch):
        seq = [torch.tensor([ids[c] for c in "^"+s+"$"], dtype=torch.long) for s in batch]
        z = nn.utils.rnn.pad_sequence(seq, batch_first=True, padding_value=0)
        return z[:, :-1], z[:, 1:]
    tr = DataLoader(train, batch_size=64, shuffle=True, collate_fn=collate, generator=torch.Generator().manual_seed(SEED))
    va = DataLoader(val, batch_size=64, shuffle=False, collate_fn=collate)
    model = SMILESRNN(vocab, 128, 256, 2)
    opt = torch.optim.Adam(model.parameters(), lr=0.001)
    lossfn = nn.CrossEntropyLoss(ignore_index=0, reduction="sum")
    OUT.mkdir(exist_ok=True)
    best = float("inf")
    history = []
    stale = 0
    checkpoint = OUT / "CDK_generator.trained.pt"
    def epoch(loader, training):
        model.train(training)
        total = tokens = 0
        with torch.set_grad_enabled(training):
            for x,y in loader:
                logits,_ = model(x)
                loss = lossfn(logits.reshape(-1,len(vocab)), y.reshape(-1))
                n = int((y != 0).sum())
                if training:
                    opt.zero_grad()
                    (loss/n).backward()
                    nn.utils.clip_grad_norm_(model.parameters(), 1.0)
                    opt.step()
                total += float(loss.detach())
                tokens += n
        return total/tokens
    for e in range(1,51):
        a,b = epoch(tr,True),epoch(va,False)
        if not np.isfinite([a,b]).all():
            raise RuntimeError("Nonfinite loss")
        history.append(dict(epoch=e,train_nll=a,val_nll=b))
        print(json.dumps(history[-1]),flush=True)
        if b < best:
            best,stale = b,0
            torch.save(dict(vocab=vocab,embedding_size=128,hidden_size=256,layers=2,model_state=model.state_dict()),checkpoint)
            best_epoch=e
        else:
            stale += 1
        if stale >= 8:
            break
    load_generator(checkpoint)
    pd.DataFrame(history).to_csv(OUT/"training_history.csv",index=False)
    report=dict(seed=SEED,train=len(train),validation=len(val),vocab_size=len(vocab),
                best_epoch=best_epoch,best_val_nll=best,epochs=len(history),
                max_train_smiles_length=max(map(len,train)),max_validation_smiles_length=max(map(len,val)),
                torch=str(torch.__version__),checkpoint_sha256=hashlib.sha256(checkpoint.read_bytes()).hexdigest(),
                input_sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in [DATA/"generator_train.csv",DATA/"generator_validation.csv"]},
                status="PASS")
    (OUT/"training_audit.json").write_text(json.dumps(report,indent=2))
    print(json.dumps(report,indent=2))
if __name__ == "__main__":
    main()
