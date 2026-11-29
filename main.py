import json,os
from bisect import bisect_left as B
from itertools import accumulate as A
from statistics import median as M
from math import log,sqrt
L=len
def F(t,v):
 idx=[*range(L(v))];s=0
 def G():
  o=sorted((v[i],i)for i in idx);w=[x[0]for x in o];return o,w,*max((w[i+1]/w[i],i)for i in range(L(w)-1))
 for _ in range(2):
  if L(idx)<2:break
  o,w,g,gi=G();hi=w[gi+1:]
  if not(g>=4 and M(w[:gi+1])*6<=M(hi)and gi+1<=.6*L(w)and L(hi)>=8):break
  idx=sorted(x[1]for x in o[gi+1:]);s=1
 if not s and L(idx)>=2:
  o,w,g,gi=G();hi=w[gi+1:];lt=sorted(t[x[1]]for x in o[:gi+1]);sp=t[-1]-t[0]
  if g>=1.45 and .15<=(gi+1)/L(w)<=.6 and M(w[:gi+1])*3.8<=M(hi)and lt and lt[-1]>t[0]+.66*sp and lt[0]<t[0]+.34*sp:idx=sorted(x[1]for x in o[gi+1:])
 return idx
def C(t,v):
 y=[log(x)for x in v];a=F(t,v);ta=[t[i]for i in a];ya=[y[i]for i in a]
 if L(ta)<15 or ta[-1]-ta[0]<14:return"insufficient_data",None
 tc=[];yc=[]
 for j in range(L(ta)):
  if 0<j<L(ta)-1 and abs(ya[j]-ya[j-1])>.9 and abs(ya[j]-ya[j+1])>.9 and abs(ya[j-1]-ya[j+1])<.45:continue
  tc.append(ta[j]);yc.append(ya[j])
 m=L(tc)
 P,Q,R,S,T=[[0,*A(z)]for z in(yc,[x*x for x in yc],tc,[x*x for x in tc],[p*q for p,q in zip(tc,yc)])]
 def ss(a,b):
  s=P[b]-P[a];return(Q[b]-Q[a]-s*s/(b-a))if b>a else 0.
 mn=lambda a,b:(P[b]-P[a])/(b-a)if b>a else 0.
 base=ss(0,m);cand=range(2,m-1,max(1,m//300))
 df=sorted(abs(yc[i+1]-yc[i])for i in range(m-1));sig=1.4826*df[L(df)//2]/sqrt(2)if df else .05
 sigok=lambda k,d:d>=max(.15,6.25*sig*sqrt(1/max(1,k)+1/max(1,m-k)))
 k=max(cand,key=lambda z:base-ss(0,z)-ss(z,m))if cand else None
 imp,dl=-1,0.
 if k is not None:
  imp,dl=base-ss(0,k)-ss(k,m),mn(k,m)-mn(0,k)
  if imp<=-1:k=None
 sp=None
 for kk in cand:
  if kk<6 or tc[kk-1]-tc[0]<10:continue
  pre=mn(0,kk)
  for w in(1.5,3,5,8,13,21):
   j=B(tc,tc[kk]+w,kk,m)
   if j-kk<3 or j>=m-1:continue
   ev=mn(kk,j)-pre;post=mn(j,m)-pre
   if ev<.15 or sum(1 for x in yc[kk:j]if x>pre+.5*ev)<.6*(j-kk)or post>min(.28,.6*ev):continue
   im=base-ss(0,kk)-ss(kk,j)-ss(j,m)
   if sp is None or im>sp[0]:sp=(im,kk,j,ev)
 hs=[]
 for kk in cand:
  if tc[-1]-tc[kk]<3:break
  e=mn(0,kk);nn=m-kk;t0=tc[kk];st,stt,sty,sy=[X[m]-X[kk]for X in(R,S,T,P)]
  num=(sty-t0*sy)-e*(st-nn*t0);den=stt-2*t0*st+nn*t0*t0;b=max(0.,num/den)if den>0 else 0.
  s2=(Q[m]-Q[kk])-2*e*sy-2*b*(sty-t0*sy)+nn*e*e+2*e*b*(st-nn*t0)+b*b*den
  hs.append((ss(0,kk)+s2,kk,b))
 imph,kh=-1,None
 if hs:
  smin=min(x[0]for x in hs)
  for s,kk,b in hs:
   if s<=smin+max(.75,.02*base)and b*(tc[-1]-tc[kk])>=.3:imph,kh=base-smin,kk
 lab,kb,eff=None,None,0.
 if sp is not None and sp[0]>=.18*base and sigok(sp[1],sp[3]):
  _,kk,j,ev=sp;blk=yc[kk:j];h=max(1,L(blk)//2)
  if not(tc[kk]-tc[kk-1]>=10 and tc[j-1]-tc[kk]<=5 and M(blk[h:])<M(blk[:h])-.05):lab,kb,eff="spike_recovery",kk,ev
 if lab is None and k is not None and imp>=.18*base and sigok(k,dl):
  post=yc[k:];rise=False
  if L(post)>=5:
   pt=tc[k:];mt=sum(pt)/L(pt);my=sum(post)/L(post);sxx=sum((x-mt)**2 for x in pt)
   sl=sum((pt[i]-mt)*(post[i]-my)for i in range(L(post)))/sxx if sxx>0 else 0.
   if sl*(pt[-1]-pt[0])>=.3 and sum((post[i]-(my+sl*(pt[i]-mt)))**2 for i in range(L(post)))<=.65*sum((x-my)**2 for x in post):rise=True
  lab,kb,eff=("sustained_rise",k,dl)if rise else("step_stable",k,dl)
 if lab is None and kh is not None and imph>=.3*base:lab,kb,eff="sustained_rise",kh,1.
 if lab is not None:
  if lab=="sustained_rise"and kh is not None:kb=kh
  if kb>=6 and tc[kb-1]-tc[0]>=10 and m-kb>=7 and tc[-1]-tc[kb]>=14:return lab,(tc[kb-1]+tc[kb])/2
  if eff>=.3 or kb>=m-6:return"insufficient_data",None
 return"no_change",None
i=os.getenv("MAKEFUN_INPUT_DIR","/input");o=os.getenv("MAKEFUN_OUTPUT_DIR","/output");os.makedirs(o,exist_ok=True)
for n in sorted(os.listdir(i)):
 if n.endswith(".in"):
  d=json.loads(open(i+"/"+n).readline());lab,on=C(d["timestamps"],d["values"]);open(o+"/"+n[:-3]+".out","w").write(json.dumps({"label":lab,"onset_time":on})+"\n")
