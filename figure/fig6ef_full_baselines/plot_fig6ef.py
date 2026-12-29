import sys,json,numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; from matplotlib.lines import Line2D
from PIL import Image
O=sys.argv[1]; plt.rcParams.update({'font.family':'Arial','pdf.fonttype':42,'svg.fonttype':'none'})
RV,RN,FU='#E47159','#3D5C6F','#F4A55F'; X0=[(115,572),(719,1176),(1331,1789)]; PXW=2001; K=7.2*72/PXW
E=json.load(open('fig6e_values.json')); z5=[0]*5; q=.24495
F={'LR':{'River':{'mean':[1]*5,'sd':z5},'Random':{'mean':[.6,1,1,1,1],'sd':[.3742,0,0,0,0]}},'SVC':{'River':{'mean':[1,1,.8,.8,.8],'sd':[0,0,q,q,q]},'Random':{'mean':[.8]*5,'sd':[q]*5}},'RF':{'River':{'mean':[.9]*5,'sd':[.2]*5},'Random':{'mean':[.7,.9,.9,.9,.9],'sd':[.4,.2,.2,.2,.2]}}}
FULL={'Fig6e':{'LR':.671,'SVC':.671,'RF':.754},'Fig6f':{'LR':1.,'SVC':.8,'RF':.9}}
NM={'LR':'Logistic regression','SVC':'Support vector classifier','RF':'Random forest'}
YL={'Fig6e':{'LR':((.38,.823),np.arange(.4,.81,.1)),'SVC':((.295,.872),np.arange(.3,.81,.1)),'RF':((.283,.871),np.arange(.3,.81,.1))},'Fig6f':{'LR':((.186,1.04),np.arange(.2,1.01,.2)),'SVC':((.53,1.07),np.arange(.6,1.01,.1)),'RF':((.26,1.14),np.arange(.3,1.11,.2))}}
for n,D in (('Fig6e',E),('Fig6f',F)):
    im=Image.open(f'published_{n}.png').convert('RGB'); h0=im.height; RH=228; GAP=128; top=h0+8; H=top+2*(RH+GAP)+4
    f=plt.figure(figsize=(7.2,7.2*H/PXW)); bg=f.add_axes([0,1-h0/H,1,h0/H]); bg.imshow(im,aspect='auto',interpolation='none'); bg.axis('off')
    tx=lambda x,y,s,px,**k: f.text(x/PXW,1-y/H,s,fontsize=px*K,**{'ha':'center','va':'center',**k})
    y1={'Fig6e':272,'Fig6f':224}[n]; tx(1815,y1,'Full: logistic\nregression',23,ha='left',linespacing=1.15)
    for r,b in enumerate(('SVC','RF')):
        yt=top+r*(RH+GAP)+62
        for (x0,x1),c in zip(X0,('LR','SVC','RF')):
            a=f.add_axes([x0/PXW,1-(yt+RH)/H,(x1-x0)/PXW,RH/H]); x=np.arange(5)
            for w,cc in (('River',RV),('Random',RN)):
                m,s=np.array(D[c][w]['mean'],float),np.array(D[c][w]['sd']); a.fill_between(x,m-s,m+s,color=cc,alpha=.3,lw=0); a.plot(x,m,'-o',color=cc,lw=2.2*K,ms=8*K,mew=0,zorder=3)
            a.axhline(FULL[n][b],color=FU,ls=(0,(5,2)),lw=2.4*K,zorder=4)
            a.set(xlim=(-.2,4.2),ylim=YL[n][c][0],xticks=x,yticks=YL[n][c][1]); a.set_xticklabels([f'Top{i}' for i in (2,4,6,8,10)]); a.yaxis.set_major_formatter('{x:.1f}')
            a.tick_params(labelsize=24*K,width=2*K,length=5*K,pad=4*K); [v.set_linewidth(2*K) for v in a.spines.values()]; a.set_ylabel('Accuracy',fontsize=25*K,labelpad=4*K); a.set_title(NM[c],fontsize=29*K,pad=7*K)
        f.legend([Line2D([],[],color=RV,marker='o',ms=8*K,mew=0,lw=2.2*K),Line2D([],[],color=RN,marker='o',ms=8*K,mew=0,lw=2.2*K),Line2D([],[],color=FU,ls=(0,(5,2)),lw=2.4*K)],['River','Random','Full'],loc='upper left',bbox_to_anchor=(1806/PXW,1-(yt-6)/H),fontsize=24*K,handlelength=1.3,borderpad=.4,labelspacing=.35,handletextpad=.5)
        tx(1815,yt+158,'Full: '+{'SVC':'support\nvector classifier','RF':'random\nforest'}[b],23,ha='left',linespacing=1.15)
    f.savefig(f'{O}/{n}.pdf',dpi=600); f.savefig(f'{O}/{n}.png',dpi=300); plt.close(f); print(n,'smallest font pt',round(23*K,2))
