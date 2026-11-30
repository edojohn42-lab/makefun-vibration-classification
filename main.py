import json,os,math
from bisect import bisect_left as B
from statistics import median as M
L=len
def F(t,v):
 i=[*range(L(v))];s=0
 for _ in range(2):
  if L(i)<2:break
  o=sorted(i,key=lambda j:v[j]);w=[v[j]for j in o];n=L(w);e=t[0];g,j=max((w[k+1]/w[k],k)for k in range(n-1));p=M(w[:j+1]);q=M(w[j+1:])
  if g<4 or p*6>q or j+1>.6*n or n-j<9:
   if s:break
   l=[t[k]for k in o[:j+1]];r=t[-1]-e
   if g>=1.45 and .15<=(j+1)/n<=.6 and p*3.8<=q and max(l)>e+.66*r and min(l)<e+.34*r:i=sorted(o[j+1:])
   break
  i=sorted(o[j+1:]);s=1
 return i
def C(t,v):
 U,V,W,X,Y="sustained_rise","step_stable","spike_recovery","insufficient_data","no_change"
 y=list(map(math.log,v));a=F(t,v);ta=[t[i]for i in a];ya=[y[i]for i in a]
 if L(ta)<15 or ta[-1]-ta[0]<14:return X,None
 tc,yc=ta[:],ya[:]
 for j in range(L(ya)-2,0,-1):
  a,b,c=ya[j-1],ya[j],ya[j+1]
  if abs(b-a)>.9 and abs(b-c)>.9 and abs(a-c)<.45:del tc[j],yc[j]
 m=L(tc);A=tc[0];Z=tc[-1];P=[0];Q=[0];R=[0];S=[0];T=[0]
 for a,b in zip(tc,yc):P+=[P[-1]+b];Q+=[Q[-1]+b*b];R+=[R[-1]+a];S+=[S[-1]+a*a];T+=[T[-1]+a*b]
 f=lambda a,b:Q[b]-Q[a]-(P[b]-P[a])**2/(b-a)
 g=lambda a,b:(P[b]-P[a])/(b-a)
 base=f(0,m);df=sorted(abs(a-b)for a,b in zip(yc,yc[1:]))
 o=lambda k,d:d>=max(.15,9.26625*df[(m-1)//2]/2**.5*(1/k+1/(m-k))**.5)
 k=None;imp=-1;sp=None;hs=[];smin=9e9
 for kk in range(2,m-1,max(1,m//300)):
  a=f(0,kk);e=g(0,kk);t0=tc[kk];im=base-a-f(kk,m)
  if im>imp:imp,k=im,kk
  if kk>5 and tc[kk-1]-A>=10:
   for w in(1.5,3,5,8,13,21):
    j=B(tc,t0+w,kk)
    if j-kk<3 or j>=m-1:continue
    ev=g(kk,j)-e;po=g(j,m)-e
    if ev<.15 or sum(x>e+.5*ev for x in yc[kk:j])<.6*(j-kk)or po>min(.28,.6*ev):continue
    im=base-a-f(kk,j)-f(j,m)
    if not sp or im>sp[0]:sp=(im,kk,j,ev)
  if Z-t0>=3:
   n2=m-kk;st,stt,sty,sy=[X[m]-X[kk]for X in(R,S,T,P)]
   u=st-n2*t0;ww=stt-2*t0*st+n2*t0*t0;num=sty-t0*sy-e*u;b=max(0.,num/ww)if ww>0 else 0.
   z=a+(Q[m]-Q[kk])-2*e*sy+n2*e*e-b*num;hs.append((z,kk,b));smin=min(smin,z)
 imph,kh=-1,None
 for z,kk,b in hs:
  if z<=smin+max(.75,.02*base)and b*(Z-tc[kk])>=.3:imph,kh=base-smin,kk
 lab,kb,eff=None,None,0
 if sp and sp[0]>=.18*base and o(sp[1],sp[3]):
  _,kk,j,ev=sp;h=max(1,(j-kk)//2)
  if tc[kk]-tc[kk-1]<10 or tc[j-1]-tc[kk]>5 or M(yc[kk+h:j])>=M(yc[kk:kk+h])-.05:lab,kb,eff=W,kk,ev
 if not lab and k is not None and imp>=.18*base and o(k,dl:=g(k,m)-g(0,k)):
  n=m-k;st=R[m]-R[k];sy=P[m]-P[k];xx=S[m]-S[k]-st*st/n;xy=T[m]-T[k]-st*sy/n;yy=Q[m]-Q[k]-sy*sy/n
  sl=xy/xx if xx>0 else 0
  r=n>4 and sl*(Z-tc[k])>=.3 and yy-sl*xy<=.65*yy
  lab,kb,eff=(U,kh or k,dl)if r else(V,k,dl)
 if not lab and kh is not None and imph>=.3*base:lab,kb,eff=U,kh,1
 if lab and kb>=6 and tc[kb-1]-A>=10 and m-kb>=7 and Z-tc[kb]>=14:return lab,(tc[kb-1]+tc[kb])/2
 if lab and(eff>=.3 or kb>=m-6):return X,None
 return Y,None
I=os.getenv("MAKEFUN_INPUT_DIR","/input");O=os.getenv("MAKEFUN_OUTPUT_DIR","/output");os.makedirs(O,exist_ok=1)
for n in os.listdir(I):
 if n[-3:]==".in":
  d=json.load(open(I+"/"+n));l,o=C(d["timestamps"],d["values"]);open(O+"/"+n[:-2]+"out","w").write(json.dumps({'label':l,'onset_time':o})+"\n")
