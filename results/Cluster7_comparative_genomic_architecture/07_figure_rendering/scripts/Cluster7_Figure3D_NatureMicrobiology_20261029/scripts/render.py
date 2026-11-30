from common import *
sys.path.append(str(ROOT/'analysis/bgcprophet_reference/.deps'))
os.environ['MPLCONFIGDIR']=str(O/'qc/mplconfig')
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager,colors as mcolors
from matplotlib.patches import Polygon,Rectangle,PathPatch
from matplotlib.path import Path as MP
from matplotlib.backends.backend_pdf import PdfPages
for fn in ['arial.ttf','arialbd.ttf','ariali.ttf']:
 p=Path('C:/Windows/Fonts')/fn
 if p.exists():font_manager.fontManager.addfont(str(p))
plt.rcParams.update({'font.family':'Arial','font.size':5.5,'svg.fonttype':'none','pdf.fonttype':42,'ps.fonttype':42,'axes.unicode_minus':False,'hatch.linewidth':.25})
G=read(O/'Figure3D_gene_annotation_evidence.tsv')
H=read(O/'Figure3D_homology_ribbons.tsv')
units={u:sorted([g for g in G if g['unit']==u],key=lambda g:int(g['start_1based'])) for u in {g['unit'] for g in G}}
pal={'GT':'#6894B6','Precursor':'#C6A15C','Tailoring':'#68A59D','Assembly/export':'#A394B6','Other/unresolved':'#D8DADD'}
gray='#60717D';dark='#28333C';magenta='#A53571'
arrows=[];ribbongeo=[];segmentsout=[];labelboxes=[];trackmaps={}
def txt(ax,x,y,s,size=5.6,**kw):
 return ax.text(x,y,s,fontsize=size,color=dark,va='center',clip_on=False,**kw)
def inline(ax,x,y,parts,size=5.1):
 for label,style in parts:
  t=txt(ax,x,y,label,size,fontstyle=style,bbox=dict(facecolor='white',edgecolor='none',pad=.1),zorder=10)
  box=t.get_window_extent(ax.figure.canvas.get_renderer()).transformed(ax.transData.inverted())
  x=box.x1+.6
def page(h):
 f=plt.figure(figsize=(183/25.4,h/25.4));a=f.add_axes([0,0,1,1]);a.set(xlim=(0,183),ylim=(0,h));a.axis('off');return f,a
def segments(unit,crop=False):
 gs=units[unit]
 if crop:
  # Native contiguous source-CDS segments: one flanking CDS on each side of every displayed partner; merge overlapping intervals.
  hit={h['target_protein'] for h in H if h['target_unit']==unit and h['display_main']=='True'}
  intervals=[]
  for i,g in enumerate(gs):
   if g['protein_accession'] in hit:intervals.append([max(0,i-1),min(len(gs)-1,i+1)])
  merged=[]
  for a,b in intervals:
   if merged and a<=merged[-1][1]+1:merged[-1][1]=max(b,merged[-1][1])
   else:merged.append([a,b])
  return [(int(gs[a]['start_1based']),max(int(g['end_1based']) for g in gs[a:b+1])) for a,b in merged]
 return [(min(int(g['start_1based']) for g in gs),max(int(g['end_1based']) for g in gs))]
def pale(c,p=.3):
 v=np.array(mcolors.to_rgb(c));return tuple(1-p*(1-v))
def drawtrack(ax,figid,unit,y,x,width,crop=False,shortlabels=True,label_side=1,compact=False,all_labels=False):
 segs=segments(unit,crop);gap=3.4;scale=(width-gap*(len(segs)-1))/sum(hi-lo+1 for lo,hi in segs)
 maps=[];curr=x;shown=[]
 for si,(lo,hi) in enumerate(segs):
  end=curr+(hi-lo+1)*scale;maps.append((lo,hi,curr,end))
  ax.plot([curr,end],[y,y],lw=.3,c='#9BA3AA',zorder=1)
  segmentsout.append(dict(figure=figid,unit=unit,segment=si+1,start_1based=lo,end_1based=hi,x0_mm=curr,x1_mm=end,mm_per_nt=scale,native_orientation=True,cropped=crop))
  if crop:
   txt(ax,(curr+end)/2,y-3.1,f'{lo:,}-{hi:,}',5,ha='center')
  if si<len(segs)-1:
   for dx in [1.1,2.1]:ax.plot([end+dx-.35,end+dx+.35],[y-.65,y+.65],lw=.55,c=dark)
  curr=end+gap
 trackmaps[figid,unit]=dict(y=y,maps=maps,scale=scale)
 for g in units[unit]:
  st,en=int(g['start_1based']),int(g['end_1based'])
  si=next((i for i,(lo,hi,_,_) in enumerate(maps) if st>=lo and en<=hi),None)
  if si is None:continue
  lo,hi,xx,ee=maps[si];x0=xx+(st-lo)*scale;x1=xx+(en+1-lo)*scale;tip=min(.7,(x1-x0)*.37);hh=.8 if compact else 1.
  points=[(x0,y-hh),(x1-tip,y-hh),(x1,y),(x1-tip,y+hh),(x0,y+hh)] if int(g['strand'])==1 else [(x1,y-hh),(x0+tip,y-hh),(x0,y),(x0+tip,y+hh),(x1,y+hh)]
  layer=g['display_evidence_layer'];cat=g['display_category'];face=pal[cat]
  if layer in ['manual_prediction','published_prediction']:face=pale(face,.28 if layer=='manual_prediction' else .5)
  hat='///' if layer in ['manual_prediction','conflict'] else '...' if layer=='published_prediction' else None
  patch=Polygon(points,closed=True,facecolor=face,edgecolor='#53616D',lw=.28,hatch=hat,zorder=4)
  gid=f"{figid}__gene__{unit}__{g['display_ID']}";patch.set_gid(gid);ax.add_patch(patch)
  center=(x0+x1)/2
  if g['verified_C7']=='True':
   marker,=ax.plot(center,y+2,marker='D',markersize=3.1,c=magenta,markeredgecolor='white',markeredgewidth=.25,zorder=7)
   marker.set_gid(f"{figid}__C7__{g['display_ID']}")
  arrows.append(dict(figure=figid,unit=unit,protein=g['protein_accession'],display_ID=g['display_ID'],SVG_id=gid,start=st,end=en,strand=g['strand'],x0_mm=x0,x1_mm=x1,y_mm=y,mm_per_nt=scale,verified_C7=g['verified_C7'],display_category=cat,evidence_layer=layer))
  shown.append((g,center,x0,x1))
 # Label only C7 proteins and displayed homology partners; bacterial compact comparator has selected source gene names.
 labelgenes={h['query_protein'] for h in H if h['query_unit']==unit and h['display_main']=='True'}|{h['target_protein'] for h in H if h['target_unit']==unit and h['display_main']=='True'}
 selected=[t for t in shown if t[0]['verified_C7']=='True' or t[0]['protein_accession'] in labelgenes or all_labels]
 if unit=='BGC0000758':selected=[t for t in shown if t[0]['source_gene'] in ['cap1A','cap1H','cap1J','cap1M','cap1O']]
 # Labels placed in three short lanes, avoiding horizontal overlaps; leaders connect exact gene centers.
 ends=[x-2]*3
 for g,c,x0,x1 in selected:

  ident=g['display_ID'];label=g['source_gene'] if unit=='BGC0000758' else ident
  if shortlabels and unit!='BGC0000758':
   label=ident[-3:] if ident.startswith(('AGH','AXN','QKU','BAG')) else ident
  w=len(label)*.91
  lane=min(range(3),key=lambda k:max(0,ends[k]+1.1+w/2-c))
  tx=min(x+width-w/2,max(c,ends[lane]+1.1+w/2));yy=y+label_side*(4.3+lane*2.8)
  ax.plot([c,tx],[y+label_side*1.05,yy-label_side*.9],c='#7F8B93',lw=.25,zorder=5)
  txt(ax,tx,yy,label,5.2,ha='center',zorder=8,bbox=dict(facecolor='white',edgecolor='none',pad=.05))
  ends[lane]=tx+w/2
 return scale
def xpos(figid,unit,nt):
 m=trackmaps[figid,unit]
 for lo,hi,x0,x1 in m['maps']:
  if lo<=float(nt)<=hi+1:return x0+(float(nt)-lo)*m['scale']
 raise AssertionError((figid,unit,nt))
def ribbons(ax,figid,all_h=False,unitscope=None):
 for h in H:
  if not all_h and h['display_main']!='True':continue
  qu,tu=h['query_unit'],h['target_unit']
  if unitscope and qu not in unitscope:continue
  if (figid,qu) not in trackmaps or (figid,tu) not in trackmaps:continue
  qy=trackmaps[figid,qu]['y'];ty=trackmaps[figid,tu]['y']
  qN=xpos(figid,qu,h['query_N_nt']);qC=xpos(figid,qu,h['query_C_nt_exclusive'])
  tN=xpos(figid,tu,h['target_N_nt']);tC=xpos(figid,tu,h['target_C_nt_exclusive'])
  qy=qy+(1.1 if qy<ty else -1.1);ty=ty+(1.1 if ty<qy else -1.1)
  dy=(ty-qy)*.42
  verts=[(qN,qy),(qN,qy+dy),(tN,ty-dy),(tN,ty),(tC,ty),(tC,ty-dy),(qC,qy+dy),(qC,qy),(qN,qy)]
  codes=[MP.MOVETO,MP.CURVE4,MP.CURVE4,MP.CURVE4,MP.LINETO,MP.CURVE4,MP.CURVE4,MP.CURVE4,MP.CLOSEPOLY]
  near=h['near_full_both80']=='True';path=PathPatch(MP(verts,codes),facecolor=gray,edgecolor=gray,alpha=.20 if near else .10,lw=.35,linestyle='-' if near else (0,(2,1)),zorder=.8)
  path.set_gid(figid+'__ribbon__'+h['homology_ID']);ax.add_patch(path)
  # dashed boundary makes partial coverage visible independently of opacity
  if not near:
   for a,b in [(qN,tN),(qC,tC)]:
    pp=PathPatch(MP([(a,qy),(a,qy+dy),(b,ty-dy),(b,ty)],[MP.MOVETO,MP.CURVE4,MP.CURVE4,MP.CURVE4]),fill=False,edgecolor='#7F8C97',lw=.3,alpha=.6,linestyle=(0,(2,1)),zorder=1)
    ax.add_patch(pp)
  ribbongeo.append(dict(figure=figid,homology_ID=h['homology_ID'],query_unit=qu,target_unit=tu,query_N_x_mm=qN,query_C_x_mm=qC,target_N_x_mm=tN,target_C_x_mm=tC,query_y_mm=qy,target_y_mm=ty,native_orientation=h['native_orientation'],near_full_both80=near))
def scalebar(ax,x,y,scale,n=2000):
 w=scale*n;ax.plot([x-w,x],[y,y],c=dark,lw=.55)
 for xx in [x-w,x]:ax.plot([xx,xx],[y-.4,y+.4],c=dark,lw=.45)
 txt(ax,x,y+1.8,f'{n/1000:g} kb',5,ha='right')
def title(ax,x,y,name,sub,italic=False):
 txt(ax,x,y,name,6.3,fontweight='bold' if not italic else 'normal',fontstyle='italic' if italic else 'normal',bbox=dict(facecolor='white',edgecolor='none',pad=.1),zorder=10)
 txt(ax,x,y-3,sub,5.1,bbox=dict(facecolor='white',edgecolor='none',pad=.1),zorder=10)
def legend(ax,y):
 labels=[('GT','GT / GT-like',8),('Precursor','Sugar precursor / redox',39),('Tailoring','Glycan modification',85),('Assembly/export','Assembly / export',126),('Other/unresolved','Other / unresolved',157)]
 for cat,lab,x in labels:
  if x==157:continue
  ax.add_patch(Rectangle((x,y-.7),2.5,1.4,facecolor=pal[cat],edgecolor='#53616D',lw=.28));txt(ax,x+3.3,y,lab,5.2)
 ax.add_patch(Rectangle((8,y-4.7),2.5,1.4,facecolor=pal['Other/unresolved'],edgecolor='#53616D',lw=.28));txt(ax,11.3,y-4,'Other / unresolved',5.2)
 txt(ax,39,y-4,'Solid: source / frozen fold',5.2)
 ax.add_patch(Rectangle((85,y-4.7),2.5,1.4,facecolor=pale(pal['GT']),edgecolor='#53616D',lw=.28,hatch='///'));txt(ax,88.3,y-4,'Pale: predicted function',5.2)
 ax.plot(127,y-4,marker='D',markersize=3.1,c=magenta);txt(ax,130,y-4,'Verified structural Cluster 7',5.2)
 txt(ax,8,y-8,'Ribbons: sequence alignment spans; dashed edges: <80% coverage in one or both proteins.',5.1)
 txt(ax,8,y-11.5,'Independent scales. Gene labels use accession suffixes where indicated; complete identifiers and evidence are in source data.',5)
def export(fig,name,dpi=450):
 fig.canvas.draw();renderer=fig.canvas.get_renderer()
 boxes=[]
 for ax in fig.axes:
  for t in ax.texts:
   box=t.get_window_extent(renderer).transformed(fig.transFigure.inverted())
   assert box.x0>=-.001 and box.x1<=1.001 and box.y0>=-.001 and box.y1<=1.001,(name,t.get_text(),box)
   boxes.append(dict(figure=name,text=t.get_text(),font_pt=t.get_fontsize(),x0=box.x0,x1=box.x1,y0=box.y0,y1=box.y1))
 labelboxes.extend(boxes)
 for ext in ['svg','pdf','png']:fig.savefig(O/(name+'.'+ext),dpi=dpi,facecolor='white')
 fig.savefig(O/'qc'/(name+'_183mm_150dpi.png'),dpi=150,facecolor='white')
def composite(version='A',full=False,trial=False):
 name=('qc/Full_reference_trial' if trial else 'Figure3D_Cluster7_Alternative_'+version);fig,ax=page(118);fid=Path(name).name
 txt(ax,2,113,'d',7,fontweight='bold');txt(ax,8,113,'Cyanophages',7,fontweight='bold');txt(ax,103,113,'Giant viruses',7,fontweight='bold')
 # Cyanophages: native order and separate nucleotide scales.
 title(ax,8,106,'S-SKS1','NC_020851.1 | 20 genes | AGH31xxx')
 ds=drawtrack(ax,fid,'S-SKS1',91,8,84)
 # saved15 overlap bracket only; do not describe displayed20 as the encoding input
 over=[g for g in units['S-SKS1'] if g['in_original_embedding_window']=='True'];end=max(int(g['end_1based']) for g in over)
 a=xpos(fid,'S-SKS1',min(int(g['start_1based']) for g in over));b=xpos(fid,'S-SKS1',end+1)
 ax.plot([a,a,b,b],[87.8,87.1,87.1,87.8],c='#737F89',lw=.4,zorder=5)

 txt(ax,(a+b)/2,85.4,'14 genes overlap frozen input',5,ha='center',bbox=dict(facecolor='white',edgecolor='none',pad=.1))
 scalebar(ax,92,84,ds)
 title(ax,8,76,'BGC0000780 | O&K-antigen','')
 inline(ax,8,73,[('Vibrio parahaemolyticus','italic'),('| BAG50xxx','normal')])
 dr=drawtrack(ax,fid,'BGC0000780',61,8,84,crop=not full)
 scalebar(ax,92,54,dr)
 txt(ax,8,54,'Full 61-CDS source' if full else 'Four native segments; breaks marked //',5,bbox=dict(facecolor='white',edgecolor='none',pad=.1))
 title(ax,8,46,'S-PRM1','NC_055761.1 | 12 genes | AXN58xxx')
 dp=drawtrack(ax,fid,'S-PRM1',31,8,84)
 scalebar(ax,92,26,dp)
 # right section
 title(ax,103,106,'CroV Tile01','NC_014637.1 | E3T512-E3T526')
 dc=drawtrack(ax,fid,'CroV',91,103,75)
 scalebar(ax,178,85,dc)
 title(ax,103,76,'Tupanvirus soda lake, first15','NC_075039.1 | QKU35xxx (148-162)')
 dt=drawtrack(ax,fid,'Tupanvirus',61,103,75)
 scalebar(ax,178,55,dt)
 if version=='A':
  ax.add_patch(Rectangle((101,23),79,24,facecolor='#F7F8FA',edgecolor='#CAD0D6',lw=.4,zorder=-1))
  txt(ax,104,44,'Shared embedding/chemotype comparator',5.8,fontweight='bold')
  inline(ax,104,40.5,[('BGC0000758 |','normal'),('Staphylococcus aureus','italic'),('capsule','normal')],5.3)
  db=drawtrack(ax,fid,'BGC0000758',32,106,68,compact=True)
  scalebar(ax,175,27,db)
  txt(ax,104,24.8,'No supported viral-reference sequence homology',5)
 else:
  title(ax,103,46,'BGC0000758 | capsule','')
  inline(ax,103,43,[('Staphylococcus aureus','italic'),('| embedding comparator only','normal')])
  db=drawtrack(ax,fid,'BGC0000758',31,103,75)
  scalebar(ax,178,26,db)
  txt(ax,103,22,'No supported viral-reference sequence homology',5)
 ribbons(ax,fid)
 legend(ax,17)
 export(fig,name);plt.close(fig)
 return name
composite('A');composite('B')
# Rendering-only trial of the full 61-CDS reference at identical main-panel width.
# Keep in qc; nested export name is intentionally handled separately.
name='Full_reference_trial';fig,ax=page(118)
txt(ax,8,113,'Full BGC0000780 context: final-width layout trial',7,fontweight='bold')
for unit,y,n,sub in [('S-SKS1',91,'S-SKS1','20 genes | AGH31xxx'),('BGC0000780',61,'BGC0000780','Full 61 CDS | BAG50xxx'),('S-PRM1',31,'S-PRM1','12 genes | AXN58xxx')]:
 title(ax,8,y+15,n,sub);s=drawtrack(ax,name,unit,y,8,84);scalebar(ax,92,y-6,s)
ribbons(ax,name);legend(ax,17)
fig.savefig(O/'qc/Full_reference_trial.pdf');fig.savefig(O/'qc/Full_reference_trial.png',dpi=450);plt.close(fig)
# Expanded supplementary view: full reference, all supported alternatives, native order.
name='Figure3D_Cluster7_Supplementary_C';fig,ax=page(164)
txt(ax,8,158,'Expanded cyanophage comparison | complete BGC0000780 source context',7,fontweight='bold')
for unit,y,titletext,sub in [('S-SKS1',134,'S-SKS1','NC_020851.1 | 33,286-48,524 | 20 CDS | AGH31xxx'),('BGC0000780',94,'BGC0000780 | Vibrio parahaemolyticus O&K-antigen','63,330-nt source record | 61 CDS | BAG50xxx'),('S-PRM1',54,'S-PRM1','NC_055761.1 | 67,660-77,260 | 12 CDS | AXN58xxx')]:
 title(ax,8,y+16,titletext,sub);s=drawtrack(ax,name,unit,y,8,167,all_labels=False);scalebar(ax,175,y-7,s)
ribbons(ax,name,all_h=True,unitscope={'S-SKS1','S-PRM1'})
txt(ax,8,40,'All 14 supported cyanophage-reference alternatives shown. Shared partners are alternatives, not independent reactions.',5.5)
txt(ax,8,36,'Complete native source CDSs, including flanking genes, are retained. Alignment metrics and gene inventories accompany this figure.',5.5)
legend(ax,23);export(fig,name)
plt.close(fig)
for ext in ['svg','pdf','png']:shutil.copyfile(O/('Figure3D_Cluster7_Alternative_A.'+ext),O/('Figure3D_Cluster7_MAIN.'+ext))
write('results/plotted_gene_geometry.tsv',arrows)
write('results/plotted_ribbon_geometry.tsv',ribbongeo)
write('results/plotted_genomic_segments.tsv',segmentsout)
write('qc/text_bounds.tsv',labelboxes)
save('qc/RENDER_SUMMARY.json',dict(status='PASS',main_width_mm=183,main_height_mm=118,Arial=True,annotation_pt_range=[5,7],native_orientation=True,ribbon_count_by_figure=dict(collections.Counter(r['figure'] for r in ribbongeo)),gene_count_by_figure=dict(collections.Counter(r['figure'] for r in arrows)),utc=now()))
print((O/'qc/RENDER_SUMMARY.json').read_text())


