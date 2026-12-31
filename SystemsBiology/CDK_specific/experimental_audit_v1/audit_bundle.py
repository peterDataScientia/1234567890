"""Reproduce the inventory and selected numerical annotations from the supplied ZIP.
No files are overwritten outside the specified output directory. No model fitting.
Usage: python audit_bundle.py INPUT.zip NEW_OUTPUT_DIR
Requires openpyxl and python-docx.
"""
import argparse, csv, hashlib, io, json, pathlib, zipfile
import openpyxl
from docx import Document

def digest(b): return hashlib.sha256(b).hexdigest()
def write_csv(path, header, rows):
    with path.open('x', newline='', encoding='utf-8') as f:
        w=csv.writer(f); w.writerow(header); w.writerows(rows)

def main():
    arg=argparse.ArgumentParser()
    arg.add_argument('zip',type=pathlib.Path); arg.add_argument('output',type=pathlib.Path)
    a=arg.parse_args(); a.output.mkdir(parents=True, exist_ok=False)
    manifest=[]; workbook=[]; seen={}; count=0; kinase=[]; ci=[]; expression=[]
    with zipfile.ZipFile(a.zip) as z:
        if z.testzip() is not None: raise ValueError('ZIP CRC failure')
        for i in z.infolist():
            if i.is_dir(): continue
            b=z.read(i); sha=digest(b); duplicate=seen.get(sha,'')
            seen.setdefault(sha,i.filename)
            manifest.append([i.filename,len(b),sha,duplicate])
            if i.filename.lower().endswith('.xlsx'):
                w=openpyxl.load_workbook(io.BytesIO(b),read_only=True,data_only=True)
                for s in w:
                    workbook.append([i.filename,s.title,s.max_row,s.max_column,duplicate])
                if i.filename.endswith('cd-23-0954_supplementary_table_2_suppst2.xlsx'):
                    for row in w.active.iter_rows(min_row=2, values_only=True):
                        if str(row[0]).startswith(('CDK2/','CDK4/','CDK6/')):
                            kinase.append(['INX-315', row[0], 100, row[1], row[2], 'Dietrich2024 Table S2', 'single concentration; different assay technologies'])
                w.close()
            if i.filename.endswith('41698_2022_311_MOESM1_ESM.docx'):
                doc=Document(io.BytesIO(b))
                for row in doc.tables[2].rows[2:]:
                    g,fc1,p1,fc3,p3=[c.text.strip() for c in row.cells]
                    expression.extend([[g,'LetR1','MCF7/S0.5',float(fc1),p1,'Al-Qasem2022 Table S3'],[g,'LetR3','MCF7/S0.5',float(fc3),p3,'Al-Qasem2022 Table S3']])
                endocrine='letrozole'
                for row in doc.tables[3].rows:
                    cell,dina,palbo,et,value,dup,classification=[c.text.strip() for c in row.cells]
                    if et.lower()=='fulvestrant': endocrine='fulvestrant'
                    try: value=float(value)
                    except ValueError: continue
                    assert value==float(dup)
                    vals=[float(v) if v not in ('','-') else '' for v in (dina,palbo,et)]
                    ci.append([cell,*vals,endocrine,value,classification,'Al-Qasem2022 Table S4','reported CI; not Bliss/HSA; blank indicates absent drug as reported'])
            count+=1
    write_csv(a.output/'manifest.csv',['archive_member','bytes','sha256','duplicate_of'],manifest)
    write_csv(a.output/'workbook_inventory.csv',['archive_member','sheet','rows_including_headers','columns','duplicate_of'],workbook)
    write_csv(a.output/'kinome_selected.csv',['drug','target_complex','concentration_nM','mean_percent_inhibition','technology','source','role'],kinase)
    write_csv(a.output/'combination_index.csv',['cell_line','dinaciclib_nM','palbociclib_nM','endocrine_drug_nM','endocrine_drug','CI','author_interaction','source','role'],ci)
    write_csv(a.output/'resistance_expression.csv',['gene','resistant','parent','fold_change','p_value_as_reported','source'],expression)
    # Human verified transcriptions of reported IC50, not raw measurements.
    records=[]
    for drug,vals in [('INX-315',[('CDK2/cyclin E1',0.6,'='),('CDK2/cyclin A2',2.5,'='),('CDK4/cyclin D1',126,'='),('CDK6/cyclin D3',349,'=')]),('PF-07104091',[('CDK2/cyclin E1',2.4,'='),('CDK2/cyclin A2',7.4,'='),('CDK4/cyclin D1',1000,'>'),('CDK6/cyclin D3',1000,'>')])]:
        for target,value,qual in vals:
            records.append([drug,target,value,qual,'nM','Dietrich2024 Fig S1C','biochemical potency prior; not intracellular occupancy'])
    write_csv(a.output/'biochemical_potency.csv',['drug','target_complex','IC50','qualifier','unit','source','role'],records)
    rows=[]
    for condition,m,t in [('parent_DMSO',266.6,360.5),('abemaciclib_resistant_on_500nM_abemaciclib',45.0,7.4),('abemaciclib_fulvestrant_resistant_on_500nM_abemaciclib_100nM_fulvestrant',23.4,7.6),('fulvestrant_resistant_on_100nM_fulvestrant',3466.0,106.2),('parent_concurrent_500nM_abemaciclib',515.3,332.2)]:
        for cell,value in [('MCF7',m),('T47D',t)]:
            rows.append([cell,condition,'INX-315',7,value,'nM',2,6,'Dietrich2024 Fig 4A','candidate validation; distinct treatment background'])
    write_csv(a.output/'cellular_ic50.csv',['cell_line','condition','drug','days','IC50','unit','biological_replicates','technical_replicates_per_biological','source','role'],rows)
    # Approximate visual digitization of bar tops. Coordinates are from the
    # 6x rendered page 20 crop (PDF points 158,66,258,155). y=399 zero; y=124 one.
    # Report only two decimal places. No replicate-level data or SD inferred.
    rows=[]
    for condition,ys in [('siNT',[124,322,361]),('siCDK4',[340,388,390]),('siCDK6',[235,367,383]),('siCDK4+siCDK6',[390,395,391])]:
        for dose,y in zip([0,100,250],ys):
            rows.append(['MCF7-WT',condition,dose,round((399-y)/275,2),'relative BrdU incorporation','approximate digitization','Kumarasamy2021 Fig 2A PDF p20','candidate calibration; map proliferation and RNAi efficiency separately'])
    write_csv(a.output/'knockdown_brdu.csv',['cell_line','knockdown','palbociclib_nM','mean','endpoint','precision','source','role'],rows)
    (a.output/'status.json').write_text(json.dumps({'archive_sha256':digest(a.zip.read_bytes()),'archive_files':count,'unique_files':len(seen),'workbooks':len(workbook),'crc_pass':True,'model_fit':False,'raw_data_redistributed':False,'knockdown_points_approximate':len(rows),'cellular_ic50_points':10,'biochemical_potency_points':len(records),'kinome_selected_points':len(kinase),'combination_index_points':len(ci),'resistance_expression_points':len(expression)},indent=2)+'\n')
if __name__=='__main__': main()
