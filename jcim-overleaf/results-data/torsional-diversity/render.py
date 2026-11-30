#!/usr/bin/env python3
"""Render the Discussion figure using only compact, archived plot inputs.

Dependencies: NumPy, Matplotlib, Pillow, RDKit. No source pools or reference
SDF files are required. Scientific values are checked by verify.py.
"""
from pathlib import Path
import io,json,hashlib
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize,to_rgb
from matplotlib.cm import ScalarMappable
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
from PIL import Image
from rdkit import Chem
from rdkit.Chem import rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D
HERE=Path(__file__).resolve().parent
FIG=HERE.parents[1]/'figures'

def main():
 config=json.loads((HERE/'molecule.json').read_text())
 evidence=json.loads((HERE/'evidence.json').read_text())
 summary=evidence['methods'];reference_counts=evidence['experimental_orientation_counts']
 arrays=np.load(HERE/'figure_arrays.npz',allow_pickle=False)
 METHODS=config['methods'];COLORS=config['category_colors']
 template=Chem.MolFromSmiles(config['smiles'])
 data={}
 for key,_,_,_ in METHODS:
  data[key]={field:arrays[key+'_'+field]for field in ['xy','cs','ring','amide','fam']}
 refxy=arrays['reference_xy']
 sel=np.isin(np.arange(1000),arrays['selected_nextmol_indices'])
 strict=arrays['strict_counts'];broad=arrays['broader_counts']
 # Figure coordinates remain exactly those used in the previous landscapes.
 points=np.concatenate([refxy,*[v['xy']for v in data.values()]]);lo=points.min(0);hi=points.max(0);center=(hi+lo)/2;half=max(hi-lo)*.55;limits=[(center[i]-half,center[i]+half)for i in range(2)]
 plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.titlesize':9,'axes.labelsize':8,'xtick.labelsize':7.5,'ytick.labelsize':7.5,'pdf.fonttype':42,'svg.fonttype':'none'})
 fig=plt.figure(figsize=(7.2,8.4))
 fig.text(.035,.994,'Torsional diversity beyond the strict rotatable-bond count',fontsize=13,fontweight='bold',va='top')
 # A: the three chemical bonds, distinguished from counted rotors.
 ax=fig.add_axes([.055,.75,.40,.18]);ax.axis('off');ax.set_title('Acetazolamide: two counted rotatable bonds',loc='left',fontsize=9,fontweight='bold')
 mol=Chem.Mol(template);rdDepictor.Compute2DCoords(mol);d=rdMolDraw2D.MolDraw2DCairo(1400,650);op=d.drawOptions();op.fixedFontSize=35;op.bondLineWidth=2.5;op.highlightBondWidthMultiplier=4
 bs=[mol.GetBondBetweenAtoms(*p).GetIdx()for p in [(7,8),(3,4),(1,3)]]
 col={b:tuple(.6+.4*v for v in to_rgb('#0072B2'if i<2 else'#D55E00'))for i,b in enumerate(bs)}
 d.DrawMolecule(mol,highlightAtoms=[],highlightBonds=bs,highlightBondColors=col);d.FinishDrawing()
 pic=ax.inset_axes([0,.28,1,.68]);pic.imshow(Image.open(io.BytesIO(d.GetDrawingText())));pic.axis('off')
 for i,p in enumerate([(7,8),(3,4),(1,3)]):
  a,b=[d.GetDrawCoords(j)for j in p];pic.annotate(str(i+1),((a.x+b.x)/2,(a.y+b.y)/2),xytext=(0,8),textcoords='offset points',ha='center',fontsize=8,fontweight='bold',bbox=dict(boxstyle='circle,pad=.15',fc='white',ec='#0072B2'if i<2 else'#D55E00',lw=.8))
 for y,text,color in [(.23,'1  Ring–sulfonyl C–S: counted','#0072B2'),(.13,'2  Ring-adjacent N–C: counted','#0072B2'),(.03,'3  Amide C(=O)–N: excluded from strict count','#D55E00')]:ax.text(0,y,text,transform=ax.transAxes,fontsize=7.5,color=color)
 # B: within-family variation, with explicitly narrow—not exactly fixed—angles.
 ax=fig.add_axes([.60,.75,.33,.17]);v=data['nextmol'];ax.scatter(*v['xy'][~sel].T,s=4,c='#E3E3E3',linewidths=0,rasterized=True)
 norm=Normalize(-180,180);cmap=plt.get_cmap('twilight_shifted');ax.scatter(*v['xy'][sel].T,c=v['cs'][sel],cmap=cmap,norm=norm,s=7,linewidths=0,rasterized=True)
 ax.set(xlim=limits[0],ylim=limits[1],xlabel='',ylabel='MDS 2 (Å)');ax.set_aspect('equal');ax.spines[['top','right']].set_visible(False)
 ax.tick_params(axis='x',labelbottom=False)
 ax.set_title('Variation within one NExT-Mol family',fontsize=9,fontweight='bold',pad=18)
 ax.text(.5,1.02,'430 samples; bonds 2 and 3 within ±5° windows',transform=ax.transAxes,ha='center',fontsize=7)
 cax=fig.add_axes([.60,.727,.33,.010]);cb=fig.colorbar(ScalarMappable(norm=norm,cmap=cmap),cax=cax,orientation='horizontal',ticks=[-180,0,180]);cb.set_label('Bond 1: C–S dihedral (°)',fontsize=7,labelpad=1);cb.ax.tick_params(labelsize=6,pad=1,length=2)
 # C–E: category maps retain the original pooled frame and share all limits.
 for j,(key,label,canonical,hue)in enumerate(METHODS):
  ax=fig.add_axes([.075+.325*j,.425,.235,.225]);v=data[key]
  for i,color in enumerate(COLORS):ax.scatter(*v['xy'][v['fam']==i].T,s=4.5,c=color,alpha=.85,linewidths=0,rasterized=True)
  ax.scatter(*refxy.T,s=8,facecolor='white',edgecolor='#222222',linewidths=.45,zorder=5)
  ax.set(xlim=limits[0],ylim=limits[1],xlabel='MDS 1 (Å)',ylabel='MDS 2 (Å)');ax.set_aspect('equal');ax.spines[['top','right']].set_visible(False)
  ax.set_title(label,color=hue,fontsize=9,fontweight='bold',pad=20)
  z=summary[key];ax.text(.5,1.02,f"COV-R {100*z['cov_r']:.1f}% · COV-P {100*z['cov_p']:.1f}%",transform=ax.transAxes,ha='center',fontsize=7)
 handles=[]
 for i,color in enumerate(COLORS):
  ring='180°-side'if i//2 else'0°-side';amide='180°-side'if i%2 else'0°-side'
  handles.append(Line2D([],[],marker='o',ls='',c=color,markersize=4,label=f'Bond 2: {ring}; bond 3: {amide}'))
 fig.legend(handles=handles,loc='lower center',bbox_to_anchor=(.52,.347),ncol=2,frameon=False,fontsize=7)
 fig.text(.52,.332,'Angular categories: 0°-side means |angle| < 90°; 180°-side means |angle| ≥ 90°.',ha='center',fontsize=6.8,color='#444444')
 # F: all-panel structural descriptor sensitivity.
 ax=fig.add_axes([.075,.09,.39,.185]);x=np.arange(15);bins=np.arange(-.5,15.5,1);s,_=np.histogram(strict,bins);b,_=np.histogram(broad,bins)
 ax.bar(x-.19,s,width=.38,color='#66717F',label='Strict');ax.bar(x+.19,b,width=.38,color='#BEC6CF',label='Broader / NonStrict')
 ax.set(xlabel='Bond count',ylabel='Molecules',xlim=(.35,14.7),ylim=(0,7),xticks=[1,2,3,4,5,6,7,8,11,13,14]);ax.yaxis.set_major_locator(MaxNLocator(integer=True));ax.spines[['top','right']].set_visible(False)
 ax.set_title('Descriptor sensitivity across 22 molecules',loc='left',fontsize=9,fontweight='bold',pad=16);ax.legend(frameon=False,fontsize=6.5,ncol=2,loc='upper right')
 ax.text(.5,-.29,'Broader count increases for 10/22 molecules; median stays 5.',transform=ax.transAxes,ha='center',fontsize=6.8)
 # G: within-example allocations versus the observed reference collection.
 ax=fig.add_axes([.66,.09,.30,.185]);names=['References (81)','NExT-Mol (1,000)','Torsional Diff. (1,000)','Qwen (1,000)'];pop=np.array([reference_counts,*[summary[k]['orientation_counts']for k,_,_,_ in METHODS]])
 fractions=pop/pop.sum(1)[:,None]*100;left=np.zeros(4)
 for i,color in enumerate(COLORS):ax.barh(np.arange(4),fractions[:,i],left=left,color=color,height=.55);left+=fractions[:,i]
 ax.set(yticks=np.arange(4),yticklabels=names,xlim=(0,100),xticks=[0,25,50,75,100],xlabel='Share of each saved collection (%)');ax.invert_yaxis();ax.spines[['top','right','left']].set_visible(False);ax.tick_params(axis='y',length=0,labelsize=6.7)
 ax.set_title('Orientation-family allocation',loc='left',fontsize=9,fontweight='bold',pad=16)
 ax.text(.5,-.29,'Grey family: 4/8 references missed by NExT-Mol.',transform=ax.transAxes,ha='center',fontsize=6.8)
 for letter,x,y in [('A',.025,.948),('B',.54,.948),('C',.025,.675),('D',.35,.675),('E',.675,.675),('F',.025,.299),('G',.54,.299)]:fig.text(x,y,letter,fontsize=11,fontweight='bold')
 for ext in ['png','pdf','svg']:fig.savefig(FIG/('figure-torsional-diversity.'+ext),dpi=330,bbox_inches='tight',pad_inches=.08)
 plt.close(fig)

 output_paths=[FIG/('figure-torsional-diversity.'+ext)for ext in ['pdf','png','svg']]
 manifest={'files':{str(p.relative_to(HERE.parents[1])):hashlib.sha256(p.read_bytes()).hexdigest()for p in output_paths},
           'inputs':{p.name:hashlib.sha256(p.read_bytes()).hexdigest()for p in [HERE/'figure_arrays.npz',HERE/'evidence.json',HERE/'molecule.json',Path(__file__)]}}
 (HERE/'rendered-files.json').write_text(json.dumps(manifest,indent=2)+'\n')

if __name__=='__main__':main()
