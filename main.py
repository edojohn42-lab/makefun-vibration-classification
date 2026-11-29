import json,os
from bisect import bisect_left as B
from itertools import accumulate as A
from statistics import median as M
from math import log
L=len
def F(t,v):
 i=[*range(L(v))];s=0
 def G():
  o=sorted((v[j],j)for j in i);w=[x[0]for x in o];return o,w,*max((w[j+1]/w[j],j)for j in range(L(w)-1))
 for _ in range(2):
  if L(i)<5:break
  o,w,g,j=G()
  if g<4 or M(w[:j+1])*6>M(w[j+1:])or L(w)-j<5:break
  i=sorted(x[1]for x in o[j+1:]);s=1
 if not s and L(i)>1:
  o,w,g,j=G();q=sorted(t[x[1]]for x in o[:j+1]);p=t[-1]-t[0]
  if g>=1.45 and .15<=(j+1)/L(w)<=.6 and M(w[:j+1])*3.8<=M(w[j+1:])and q[-1]>t[0]+.66*p and q[0]<t[0]+.34*p:i=sorted(x[1]for x in o[j+1:])
 return i
def C(t,v):
 U,V,W,X,Y="sustained_rise","step_stable","spike_recovery","insufficient_data","no_change"
 y=list(map(log,v));a=F(t,v);ta=[t[i]for i in a];ya=[y[i]for i in a]
 if L(ta)<15 or ta[-1]-ta[0]<14:return X,None
 tc=[];yc=[]
 for j in range(L(ta)):
  if 0<j<L(ta)-1 and abs(ya[j]-ya[j-1])>.9 and abs(ya[j]-ya[j+1])>.9 and abs(ya[j-1]-ya[j+1])<.45:continue
  tc.append(ta[j]);yc.append(ya[j])
 m=L(tc)
 P,Q,R,S,T=[[0,*A(z)]for z in(yc,[x*x for x in yc],tc,[x*x for x in tc],[p*q for p,q in zip(tc,yc)])]
 def f(a,b):return Q[b]-Q[a]-(P[b]-P[a])**2/(b-a)
 g=lambda a,b:(P[b]-P[a])/(b-a)
 base=f(0,m);cand=range(2,m-1,max(1,m//300))
 df=sorted(abs(a-b)for a,b in zip(yc,yc[1:]));sig=1.4826*df[L(df)//2]/2**.5 if df else .05
 o=lambda k,d:d>=max(.15,6.25*sig*(1/k+1/(m-k))**.5)
 k=None;imp=-1;sp=None;hs=[]
 for kk in cand:
  a=f(0,kk);e=g(0,kk);im=base-a-f(kk,m)
  if im>imp:imp,k=im,kk
  if kk>5 and tc[kk-1]-tc[0]>=10:
   for w in(3,8,21):
    j=B(tc,tc[kk]+w,kk)
    if j-kk<3 or j>=m-1:continue
    ev=g(kk,j)-e;po=g(j,m)-e
    if ev<.15 or sum(x>e+.5*ev for x in yc[kk:j])<.6*(j-kk)or po>min(.28,.6*ev):continue
    im=base-a-f(kk,j)-f(j,m)
    if not sp or im>sp[0]:sp=(im,kk,j,ev)
  if tc[-1]-tc[kk]>=3:
   n2=m-kk;t0=tc[kk];st,stt,sty,sy=[Z[m]-Z[kk]for Z in(R,S,T,P)]
   u=st-n2*t0;ww=stt-2*t0*st+n2*t0*t0;num=sty-t0*sy-e*u;b=max(0.,num/ww)if ww>0 else 0.
   hs.append((a+(Q[m]-Q[kk])-2*e*sy+n2*e*e-b*num,kk,b))
 imph,kh=-1,None
 smin=min([z[0]for z in hs],default=9e9)
 for z,kk,b in hs:
  if z<=smin+max(.75,.02*base)and b*(tc[-1]-tc[kk])>=.3:imph,kh=base-smin,kk
 lab,kb,eff=None,None,0
 if sp and sp[0]>=.18*base and o(sp[1],sp[3]):
  _,kk,j,ev=sp;pre=g(0,kk)
  while kk>4 and sum(yc[kk-3:kk])>3*pre+.9*ev:kk-=1
  lab,kb,eff=W,kk,ev
 if not lab and k is not None and imp>=.18*base and o(k,dl:=g(k,m)-g(0,k)):
  lab,kb,eff=(U,k,dl)if kh is not None and imp-imph<=max(.5,.03*base)else(V,k,dl)
 if not lab and kh is not None and imph>=.3*base:lab,kb,eff=U,kh,1
 if lab:
  if lab==U and kh is not None:
   kb=kh;e0=g(0,kb);rr=g(kb,m)-e0
   while kb>8 and sum(yc[kb-3:kb])>3*e0+.75*rr:kb-=1
  if kb>=6 and tc[kb-1]-tc[0]>=10 and m-kb>=7 and tc[-1]-tc[kb]>=14:return lab,(tc[kb-1]+tc[kb])/2
  if eff>=.3 or kb>=m-6:return X,None
 return Y,None
I=os.getenv("MAKEFUN_INPUT_DIR","/input");O=os.getenv("MAKEFUN_OUTPUT_DIR","/output");os.makedirs(O,exist_ok=1)
for n in os.listdir(I):
 if n[-3:]==".in":
  d=json.load(open(I+"/"+n));l,on=C(d["timestamps"],d["values"]);open(O+"/"+n[:-2]+"out","w").write(json.dumps({'label':l,'onset_time':on})+"\n")
