import json,os
from bisect import bisect_left as B
from math import log
from statistics import median as M
L=len
def C(t,v):
 y=[log(x)for x in v];m=L(y);s=sorted(y)
 g,gi=max(((s[j+1]-s[j],j)for j in range(m-1)),default=(0.,0))
 if g>1.2 and m-gi>8 and gi<.7*m and M(s[gi+1:])-M(s[:gi+1])>1.9:
  k=[j for j in range(m)if y[j]>s[gi]];t=[t[j]for j in k];y=[y[j]for j in k];m=L(y)
 if m<15 or t[-1]-t[0]<14:return"insufficient_data",None
 tc=[];yc=[]
 for j in range(m):
  if 0<j<m-1 and abs(y[j]-y[j-1])>.9 and abs(y[j]-y[j+1])>.9 and abs(y[j-1]-y[j+1])<.45:continue
  tc.append(t[j]);yc.append(y[j])
 t,y=tc,yc;m=len(y)
 P=[0.];Q=[0.];R=[0.]
 for a,b in zip(t,y):P+=[P[-1]+b];Q+=[Q[-1]+b*b];R+=[R[-1]+a]
 ss=lambda a,b:Q[b]-Q[a]-(P[b]-P[a])**2/(b-a)
 mn=lambda a,b:(P[b]-P[a])/(b-a)
 base=ss(0,m);sg=M([abs(b-a)for a,b in zip(y,y[1:])]);S=max(.3,2.5*sg)
 sp=None
 for kk in range(4,m-3,max(1,m//800)):
  if t[kk-1]-t[0]<5:continue
  pm=mn(max(0,kk-12),kk)
  for w in(2,4,7,12,20):
   j=B(t,t[kk]+w,kk)
   if j-kk<3 or j>=m-1:continue
   ev=mn(kk,j)-pm
   if ev<.25 or mn(j,m)-pm>min(.3,.5*ev):continue
   z=base-ss(0,kk)-ss(kk,j)-ss(j,m)
   if sp is None or z>sp[0]:sp=(z,kk,j)
 lab=None
 if sp:
  _,kk,j=sp;pl=M(y[max(0,kk-12):kk]);ev=M(y[kk:j])-pl
  if ev>=S and sum(1for x in y[kk:j]if x>pl+.5*ev)>=.6*(j-kk):lab,kb,eff="spike_recovery",kk,ev
 if lab is None:
  k=2;imp=0.
  for kk in range(2,m-1):
   z=base-ss(0,kk)-ss(kk,m)
   if z>imp:imp,k=z,kk
  if imp>=.18*base:
   dl=M(y[k:])-M(y[:k])
   if dl>=max(.15,6.5*sg*(1/k+1/(m-k))**.5):
    h=(m-k)//2
    if h and mn(k+h,m)-mn(k,k+h)>=.2*dl:lab,kb,eff="sustained_rise",k,dl
    else:lab,kb,eff="step_stable",k,dl
 if lab is None:return"no_change",None
 if lab=="sustained_rise":
  th=M(y[:kb])+.08*eff
  while kb>1 and y[kb-1]>th:kb-=1
 on=(t[kb-1]+t[kb])/2
 if kb>=6 and t[kb-1]-t[0]>=10 and m-kb>=7 and t[-1]-t[kb]>=14:return lab,on
 if m-kb<=5 and eff>=.3:return"insufficient_data",None
 if eff>=.5:return lab,on
 return("insufficient_data",None)if eff>=.3 else("no_change",None)
G=os.getenv;I=G("MAKEFUN_INPUT_DIR","/input");O=G("MAKEFUN_OUTPUT_DIR","/output");os.makedirs(O,exist_ok=1)
for n in os.listdir(I):
 if n[-3:]==".in":
  d=json.load(open(I+"/"+n));l,o=C(d["timestamps"],d["values"]);open(O+"/"+n[:-2]+"out","w").write(json.dumps({"label":l,"onset_time":o})+"\n")
