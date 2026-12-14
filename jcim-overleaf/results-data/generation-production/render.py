from pathlib import Path
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
out=Path(__file__).parent
values=json.loads((out/'runtime-values.json').read_text())
q=values['reference']['qwen']
l=values['reference']['loqi_extrapolated']
qa=values['optimized']['qwen_including_preparation']
la=values['optimized']['loqi_allocation']
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.spines.top':False,'axes.spines.right':False,'axes.labelcolor':'#343B43','text.color':'#343B43','xtick.color':'#343B43','ytick.color':'#343B43','svg.fonttype':'none'})
fig,axes=plt.subplots(1,2,figsize=(7.5,2.8))
colors=['#0072B2','#E69F00']
for ax,vals,title,lim in zip(axes,[[q,l],[qa,la]],['A  Reference implementations','B  Optimized implementations'],[14,.8]):
 bars=ax.bar(['Qwen','LoQI'],vals,color=colors,width=.53,zorder=3)
 ax.set_title(title,loc='left',pad=14,fontsize=10)
 ax.set_ylabel('B200 GPU-hours / million attempts')
 ax.set_ylim(0,lim);ax.grid(axis='y',color='#E3E8EC',zorder=0)
 for bar,val in zip(bars,vals):ax.text(bar.get_x()+bar.get_width()/2,val+lim*.035,f'{val:.2f}',ha='center',fontweight='bold',fontsize=10)
fig.subplots_adjust(left=.10,right=.98,bottom=.14,top=.86,wspace=.45)
for ext in ['png','pdf','svg']:
 fig.savefig(out.parents[1]/'figures'/f'figure-generation-runtime.{ext}',dpi=180)

svg=out.parents[1]/'figures/figure-generation-runtime.svg'
svg.write_text('\n'.join(line.rstrip() for line in svg.read_text().splitlines())+'\n')
