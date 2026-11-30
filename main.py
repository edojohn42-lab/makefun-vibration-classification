import json,os
from bisect import bisect_left as B
from math import log
from statistics import median as M
L=len
def C(t,v):
 y=[log(x) for x in v];i=list(range(L(y)))
 for _ in range(2):
  m=L(i)
  if m<12:break
  s=sorted(i,key=lambda j:y[j]);g=-1;gi=0
  for j in range(m-1):
   d=y[s[j+1]]-y[s[j]]
   if d>g:g,gi=d,j
  lo,hi=s[:gi+1],s[gi+1:]
  if g<1.2 or L(hi)<8 or L(lo)>.7*m or M([y[j] for j in hi])-M([y[j] for j in lo])<1.9:break
  i=sorted(hi)
 ta=[t[j] for j in i];ya=[y[j] for j in i]
 if L(ta)<15 or ta[-1]-ta[0]<14:return"insufficient_data",None
 tc=[];yc=[]
 for j in range(L(ya)):
  if 0<j<L(ya)-1 and abs(ya[j]-ya[j-1])>.9 and abs(ya[j]-ya[j+1])>.9 and abs(ya[j-1]-ya[j+1])<.45:continue
  tc.append(ta[j]);yc.append(ya[j])
 m=L(tc);P=[0.];Q=[0.];R=[0.]
 for a,b in zip(tc,yc):P+=[P[-1]+b];Q+=[Q[-1]+b*b];R+=[R[-1]+a]
 ss=lambda a,b:Q[b]-Q[a]-(P[b]-P[a])**2/(b-a)
 mn=lambda a,b:(P[b]-P[a])/(b-a)
 base=ss(0,m)
 if base<=1e-12:return"no_change",None
 df=sorted(abs(yc[j+1]-yc[j]) for j in range(m-1));sg=df[(m-1)//2]
 ok=lambda k,d:d>=max(.15,6.5*sg*(1/k+1/(m-k))**.5)
 k=None;imp=-1
 for kk in range(2,m-1):
  z=base-ss(0,kk)-ss(kk,m)
  if z>imp:imp,k=z,kk
 sp=None
 for kk in range(4,m-3,max(1,m//800)):
  if tc[kk-1]-tc[0]<5:continue
  pm=mn(max(0,kk-12),kk)
  for w in(2,4,7,12,20):
   j=B(tc,tc[kk]+w,kk)
   if j-kk<3 or j>=m-1:continue
   ev=mn(kk,j)-pm
   if ev<.25 or mn(j,m)-pm>min(.3,.5*ev):continue
   z=base-ss(0,kk)-ss(kk,j)-ss(j,m)
   if sp is None or z>sp[0]:sp=(z,kk,j)
 lab=None;kb=None;eff=0.
 if sp is not None:
  _,kk,j=sp;pl=M(yc[max(0,kk-12):kk]);ev=M(yc[kk:j])-pl;blk=yc[kk:j];fr=sum(1 for x in blk if x>pl+.5*ev)/L(blk) if ev>0 else 0;h=max(1,L(blk)//2)
  if ev>=max(.3,2.5*sg) and fr>=.6 and not(tc[kk]-tc[kk-1]>=10 and tc[j-1]-tc[kk]<=3 and M(blk[h:])<M(blk[:h])-.05):lab,kb,eff="spike_recovery",kk,ev
 if lab is None and imp>=.18*base:
  dl=M(yc[k:])-M(yc[:k])
  if ok(k,dl):
   h=(m-k)//2;sl=(mn(k+h,m)-mn(k,k+h))/(((R[m]-R[k+h])/(m-k-h))-((R[k+h]-R[k])/h)) if h else 0.
   if m-k>4 and sl*(tc[-1]-tc[k])>=.3:lab,kb,eff="sustained_rise",k,dl
   else:lab,kb,eff="step_stable",k,dl
 if lab is not None:
  pg=yc[max(0,kb-12):kb] if lab=="spike_recovery" else yc[:kb];th=M(pg)+(.08 if lab=="sustained_rise" else .3)*eff
  while kb>1 and yc[kb-1]>th:kb-=1
  if kb>=6 and tc[kb-1]-tc[0]>=10 and m-kb>=7 and tc[-1]-tc[kb]>=14:return lab,(tc[kb-1]+tc[kb])/2
  if m-kb<=5 and eff>=.3:return"insufficient_data",None
  if eff>=.5:return lab,(tc[kb-1]+tc[kb])/2
  if eff>=.3:return"insufficient_data",None
  return"no_change",None
 return"no_change",None
I=os.getenv("MAKEFUN_INPUT_DIR","/input");O=os.getenv("MAKEFUN_OUTPUT_DIR","/output");os.makedirs(O,exist_ok=1)
for n in os.listdir(I):
 if n[-3:]==".in":
  d=json.load(open(I+"/"+n));l,o=C(d["timestamps"],d["values"]);open(O+"/"+n[:-2]+"out","w").write(json.dumps({"label":l,"onset_time":o})+"\n")
