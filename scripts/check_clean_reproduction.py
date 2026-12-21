"""Reproduce from the deliverable zip; require a new successful process and reports."""
from pathlib import Path
import tempfile,zipfile,subprocess,sys,os,json,datetime
import pandas as pd
ROOT=Path(__file__).resolve().parents[1]
archive=ROOT/'submission/ISBR_Zolotarev_Reproducibility.zip'
target=Path(tempfile.mkdtemp(prefix='pdl1-clean-reproduction-',dir='/tmp'))
with zipfile.ZipFile(archive) as z:z.extractall(target)
# Remove cached reports and PDFs: they cannot make a failed rerun appear successful.
for name in ['validation_analysis.json','validation_submission.json','pdf_render_validation.json','clean_reproduction.json']:(target/'results'/name).unlink(missing_ok=True)
for p in (target/'submission').glob('*.pdf'):p.unlink()
env=os.environ.copy();env['PDL1_PYTHON']=sys.executable
started=datetime.datetime.now(datetime.timezone.utc).isoformat();p=subprocess.run(['bash',str(target/'scripts/run_all.sh')],cwd=target,env=env,capture_output=True,text=True)
(ROOT/'logs/clean-reproduction.log').write_text(p.stdout+'\n'+p.stderr)
r={'archive':str(archive.relative_to(ROOT)),'clean_directory':str(target),'started_utc':started,'return_code':p.returncode,'all_passed':False,'cached_validation_reports_removed':True,'cached_pdfs_removed':True,'numerical_tables_equal':{}}
if p.returncode==0:
 a=json.load(open(target/'results/validation_analysis.json'));b=json.load(open(target/'results/validation_submission.json'));c=json.load(open(target/'results/pdf_render_validation.json'));r['analysis_checks']=len(a['checks']);r['submission_checks']=len(b['checks']);r['pdf_pages_rendered']=len(c['pages'])
 for name in ['structure_audit.csv','reference_contact_edges.csv','positional_windows.csv','interface_residues.csv','confidence_by_region.csv','directional_pae.csv','domain_superpositions.csv']:
  pd.testing.assert_frame_equal(pd.read_csv(ROOT/'results'/name),pd.read_csv(target/'results'/name));r['numerical_tables_equal'][name]=True
 r['all_passed']=a['all_passed'] and b['all_passed'] and c['all_pages_rendered']
(ROOT/'results/clean_reproduction.json').write_text(json.dumps(r,indent=2));print(json.dumps(r,indent=2))
if not r['all_passed']:print(p.stdout,p.stderr);raise SystemExit('Fresh archive reproduction failed; see logs/clean-reproduction.log')
