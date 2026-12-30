# Numerical data availability — verified file inspection
Audit source: GitHub Actions run 52803817061, dataset commit 210f1c0. Files were retrieved from that repository and inspected as XLSX XML or MATLAB metadata without executing any upstream code.

## He 2020
- `12800861/rsif20200339_si_006.xlsx`: six worksheets, Westernblot Rep1/2/3 (236 numeric-valued cells per sheet), Cell number Rep1/2/3 (181, 180, 180 numeric-valued cells respectively).
- `12800873/rsif20200339_si_007.xlsx`: Sheet1, 62 XML rows and 23,600 numeric-valued cells. Upstream describes 400 parameter sets. Numeric-valued cells do not imply independent observations.
- `12800867/rsif20200339_si_005.xml`: SBML model; three MATLAB source files are also present.

## He 2023
- `Zenodo7792216/cellnum.mat`: 24 top-level variables, including 14 3×8 and one 4×8 double arrays for hormonal/drug or alternating regimens; 1×1 long-term structure, 3×1 array, seven 1×3 synergy arrays. Axes, units and replicate identities must be checked against the paper/code.
- `Zenodo7792216/protein.mat`: three 1×1 MATLAB structures (MonoAlter, meanval, semval). Nested values not audited here.
- Six MATLAB scripts present; article supplement endpoint failed HTTP 500; Zenodo deposit succeeded.

## Other sources
- WEE1 repository: 70 structured/numeric candidates, including 12 files under data/coulter counter, two raw dose-response workbooks, protein workbooks, derived MATLAB arrays and Excel tables. Raw and derived observations are not interchangeable; no cell-by-cell content audit yet.
- Figshare 25770186: western blot PPTX source files; 3 saved, 2 downloaded but excluded by total size cap, 2 not downloaded by individual size cap. No validated numeric table.
- ACS 14766327: CSV downloaded and hashed, not redistributed under conservative treatment of CC BY-NC 4.0. Numerical contents not validated here.
- eLife 104545: statistics summary DOCX and MDAR checklist DOCX saved; XML lookup failed, so full figure source-data inventory was not recovered. RNA-seq accession reported in article: GSE279160; not downloaded.
- No data are yet established as a direct four-arm validation set for untreated, CDK4/6, CDK2/4/6, and CDK2/4 with CDK6 sparing. Prioritize He 2020 for reproduction/calibration; evaluate other data and specific perturbations before claiming external validation. No existing MSc models or holdouts modified.
