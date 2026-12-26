"""Heuristic citation audit; manually verify all flags.
Usage: python audit_references.py proposal.docx audit.csv
Requires python-docx.
"""
import re, csv, sys
from docx import Document
d=Document(sys.argv[1])
p=[x.text.strip() for x in d.paragraphs]
i=next(i for i,x in enumerate(p) if re.fullmatch(r'(?:\d+(?:\.\d+)*\.?\s*)?References',x,re.I))
body='\n'.join(p[:i]+[c.text for t in d.tables for r in t.rows for c in r.cells])
refs=p[i+1:]
rows=[]
keys=set()
dois=set()
for r in refs:
    m=re.match(r'^(.+?)(?:,|\s+\()' ,r)
    y=re.search(r'\((\d{4}[a-z]?|n\.d\.)\)',r)
    if not m or not y: continue
    author=m.group(1).strip()
    year=y.group(1)
    keys.add((author.casefold(),year))
    matched=bool(re.search(re.escape(author)+r'[^\n;()]{0,100}(?:\(\s*)?'+re.escape(year)+r'\b',body,re.I))
    doi=re.search(r'10\.\d{4,9}/[^\s]+',r,re.I)
    v=doi.group().rstrip('.,;').lower() if doi else ''
    rows.append([author,year,'candidate_match' if matched else 'potentially_uncited',v,'duplicate_doi' if v and v in dois else '',r])
    if v: dois.add(v)
for m in re.finditer(r'([\wÀ-ž-]+)\s+et al\.\s*,?\s*\(?\s*(\d{4}[a-z]?)',body):
    a,y=m.groups()
    if not any(k==a.casefold() or k.endswith(' '+a.casefold()) for k,z in keys if z==y):
        rows.append([a,y,'potentially_missing','','',''])
with open(sys.argv[2],'w',newline='',encoding='utf-8-sig') as f:
    w=csv.writer(f); w.writerow(['author','year','status','doi','duplicate_flag','reference']); w.writerows(rows)
print('Flags require manual review; no external metadata verification performed.')
