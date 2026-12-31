"""Public-data accessibility audit; outcome-blind inventory, no calibration."""
import pathlib, os, json, hashlib, io, zipfile, re, csv, datetime
import requests
from openpyxl import load_workbook
from xml.etree import ElementTree as ET
base=pathlib.Path(__file__).resolve().parent
out=base/'results/hafner_data_audit_v14'
out.mkdir(parents=True,exist_ok=True)
limit=35*1024*1024
records=[]; schemas=[]; metadata={}
doi='10.1016/j.chembiol.2019.05.005'
session=requests.Session()
session.headers['User-Agent']='Hafner2019-public-research-reproduction-audit/1.0'
def grab(url,label):
    row={'label':label,'source_url':url,'status':'not_attempted','bytes':0,'sha256':None}
    records.append(row)
    try:
        with session.get(url,stream=True,timeout=(12,25),allow_redirects=True) as r:
            row['http_status']=r.status_code
            row['content_type']=r.headers.get('Content-Type','')
            if not r.ok:
                row['status']='http_error';return None
            data=bytearray()
            for b in r.iter_content(65536):
                data+=b
                if len(data)>limit: raise ValueError('size limit')
            row.update(status='downloaded',bytes=len(data),sha256=hashlib.sha256(data).hexdigest())
            print(label,r.status_code,len(data),row['sha256'],flush=True)
            return bytes(data)
    except Exception as e:
        row['status']='failed';row['error_type']=type(e).__name__
        print(label,row['status'],row['error_type'],flush=True)
        return None
def inspect(b,label):
    if b is None:return
    if zipfile.is_zipfile(io.BytesIO(b)):
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            names=z.namelist()
            if '[Content_Types].xml' in names:
                if sum(i.file_size for i in z.infolist())>100*1024*1024:
                    schemas.append({'label':label,'status':'uncompressed_workbook_over_limit'});return
                try:
                    wb=load_workbook(io.BytesIO(b),read_only=True,data_only=True)
                    for ws in wb:
                        # Headers only: no numeric endpoint values exported.
                        cols=[]
                        for cell in next(ws.iter_rows(min_row=1,max_row=1),[]):
                            if isinstance(cell.value,str):cols.append(cell.value[:100])
                        # Count numeric cells without exporting their values.
                        n=0
                        for row in ws.iter_rows(min_row=2,values_only=True):
                            n+=sum(isinstance(v,(int,float)) and not isinstance(v,bool) for v in row)
                        schemas.append({'label':label,'sheet':ws.title,'rows':ws.max_row,'columns':ws.max_column,'text_headers':cols,'numeric_cells':n,'status':'numeric_workbook' if n else 'no_numeric_cells'})
                    wb.close()
                except Exception as e:schemas.append({'label':label,'status':'workbook_inspection_failed','error_type':type(e).__name__})
            else:
                schemas.append({'label':label,'status':'zip_inventory','members':names[:100]})
                for item in z.infolist():
                    if item.file_size<=limit and re.search(r'(?:table[ _-]*s?6|supplement[ _-]*6|syn18488097).*\.(?:xlsx|csv|tsv)$',item.filename,re.I):
                        data=z.read(item);records.append({'label':label+':'+item.filename,'status':'extracted','bytes':len(data),'sha256':hashlib.sha256(data).hexdigest()});inspect(data,label+':'+item.filename)
    elif b.startswith(b'<!') or b[:500].lower().find(b'<html')!=-1:
        schemas.append({'label':label,'status':'html_not_data'})
    else:
        try:
            t=b.decode('utf-8-sig')
            if t.lstrip().startswith(('{','[')):
                schemas.append({'label':label,'status':'json_not_tabular_data'});return
            sample=t[:4000];dialect=csv.Sniffer().sniff(sample,delimiters=',\t;')
            reader=csv.reader(io.StringIO(t),dialect)
            header=next(reader);count=0;numeric=0
            for row in reader:
                count+=1
                for cell in row:
                    try:float(cell);numeric+=1
                    except ValueError:pass
            schemas.append({'label':label,'status':'numeric_table' if numeric else 'no_numeric_cells','headers':header,'data_rows':count,'numeric_cells':numeric})
        except Exception:schemas.append({'label':label,'status':'unrecognized_format'})
# Source entity path and anonymous download, not private file handle or login.
api='https://repo-prod.prod.sagebase.org/repo/v1/entity/'
for ident in ['syn18488097','syn18488094']:
    b=grab(api+ident,ident+'_metadata')
    if b:
        try:
            j=json.loads(b)
            metadata[ident]={k:j.get(k) for k in ('id','name','versionNumber','concreteType','parentId')}
            if j.get('id')==ident:
                inspect(grab(api+ident+'/file?redirect=true',ident+'_file'),ident+'_file')
        except Exception as e:metadata[ident]={'error_type':type(e).__name__}
# Alternate public publication supplementary route, if publicly available.
xml=grab('https://www.ebi.ac.uk/europepmc/webservices/rest/MED/31178407/fullTextXML','europepmc_med_xml')
if not xml:
    xml=grab('https://www.ebi.ac.uk/europepmc/webservices/rest/PMC6936329/fullTextXML','europepmc_pmc_xml')
if xml:
    try:
        tree=ET.fromstring(xml)
        metadata['publication']={'article_ids':[x.text for x in tree.findall('.//article-id')],'license':[x.attrib for x in tree.findall('.//license')],'supplement_links':[x.attrib for x in tree.findall('.//supplementary-material')]}
    except Exception as e: metadata['publication']={'error_type':type(e).__name__}
b=grab('https://www.ebi.ac.uk/europepmc/webservices/rest/PMC6936329/supplementaryFiles','europepmc_supplementary')
inspect(b,'europepmc_supplementary')
report={'article_doi':doi,'pmcid':'PMC6936329','catalogue':'https://lincs.hms.harvard.edu/hafner-mills-etal-2019/index.html','terms':'https://lincs.hms.harvard.edu/terms/index.html','attribution':'Hafner et al. 2019; HMS LINCS; NIH P50-GM107618, U54 CA225088, U54 HL127365','utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'metadata':metadata,'downloads':records,'schemas':schemas,'raw_archived':False,'reason':'Unrestricted redistribution not confirmed; metadata and hashes only. No outcomes used in model fitting.'}
(out/'acquisition_manifest.json').write_text(json.dumps(report,indent=2))
num=[x for x in schemas if x.get('status') in ('numeric_workbook','numeric_table')]
summary={'attempts':len(records),'numeric_sheets_or_tables':len(num),'public_numeric_available':bool(num),'raw_archived':False,'validation_executed':False}
(out/'status.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary))
