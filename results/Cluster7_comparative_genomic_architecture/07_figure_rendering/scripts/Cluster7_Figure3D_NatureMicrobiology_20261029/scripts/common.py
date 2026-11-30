import csv,json,hashlib,sys,os,re,shutil,datetime,subprocess,time,collections
from pathlib import Path
csv.field_size_limit(10000000)
ROOT=Path(__file__).resolve().parents[3]
O=Path(__file__).resolve().parents[1]
A=ROOT/'analysis'
CY=A/'cyanophage_manual_reference_followup_20261028'
CO=A/'cyanophage_reference_biosynthetic_composition_20261028'
PF=A/'S_SKS1_Figure3D_comparative_architecture_20261028'
CR=A/'CroV_MIBiG_chemotype_gene_organization_20261028'
TU=A/'Tupanvirus_soda_lake_C7_glycan_comparison_20261029'
SH=A/'CroV_Tupan_C7_shared_MIBiG_reference_20261029'
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(1048576),b''):h.update(b)
 return h.hexdigest()
def read(p):
 with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f,delimiter='\t'))
def write(p,rows,fields=None):
 fields=fields or list(dict.fromkeys(k for r in rows for k in r))
 with (O/p).open('w',encoding='utf-8',newline='') as f:
  w=csv.DictWriter(f,fieldnames=fields,delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
def save(p,v):(O/p).write_text(json.dumps(v,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
def plain(p,t):(O/p).write_text(t,encoding='utf-8')
def inspect():
 for base,f,keys in [
 (CY,'S_SKS1_S_PRM1_verified_manual_crosswalk.tsv',['protein_id','YP_accession','virus','start_1based','end_1based','strand','product','manual_function','manual_fold','verified_Figure2_cluster_json','in_original_saved_window']),
 (PF,'gene_function_evidence.tsv',['unit','kind','gene_ID','display_category','manual_only_category','function_evidence','verified_C7']),
 (TU,'Tupan_CroV_gene_repertoire_evidence.tsv',['unit','protein_id','source_categories','published_predicted_additional_categories','manual_only_additional_categories']),
 (SH,'reference_complete_gene_inventory.tsv',[]),
 (SH,'inputs/candidate_BGC_metadata.tsv',[]),
 (SH,'candidate_frozen_chemical_evidence.tsv',[]),
 (TU,'Tupan_verified26_accession_annotation_crosswalk.tsv',[]),
 (TU,'inputs/CroV_verified35_crosswalk.tsv',[]),
 (SH,'shared_Top20_reference_ranking.tsv',[])]:
  rs=read(base/f)
  print('\nFILE',base.name,f,len(rs),'FIELDS',list(rs[0]))
  if keys:
   for r in rs:print({k:r.get(k) for k in keys})
  else:print(str(rs[0])[:3500])
 h=[r for r in read(CY/'cyanophage_reference_protein_homology.tsv') if r['reference_BGC']=='BGC0000780' and r['evidence_tier']!='EXPLORATORY_ONLY']
 print('\nHOMOLOGY0780',len(h))
 for r in h:print({k:r[k] for k in ['GenBank_protein','YP_accession','reference_protein','reference_product','identity_exact','query_coverage_exact','target_coverage_exact','evalue','bits','qstart','qend','tstart','tend','evidence_tier','extent']})
if __name__=='__main__':inspect()

