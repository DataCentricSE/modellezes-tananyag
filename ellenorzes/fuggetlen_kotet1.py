# Független újraszámolás az I. kötethez – a KÖNYV egyenleteiből felírva (nem a repó MATLAB/Python kódjából),
# más megoldókkal (Radau, BDF, LSODA, kvadratúra). Futtatás: python ellenorzes/fuggetlen_kotet1.py  (kb. 3 perc)
# A kiírt értékek a könyv megfelelő példáinak és feladatainak számaival vethetők össze (lásd docs/atnezes_kotet1.md).
import numpy as np
from scipy.integrate import solve_ivp, quad, trapezoid
from scipy.optimize import brentq, least_squares, minimize
from scipy.special import gammaln
P=lambda *a: print(*a)
# --- ch01 oregonátor periódus
f=lambda t,y:[77.27*(y[1]+y[0]*(1-8.375e-6*y[0]-y[1])),(y[2]-(1+y[0])*y[1])/77.27,0.161*(y[0]-y[2])]
s=solve_ivp(f,[0,1000],[1,2,3],method='Radau',rtol=1e-9,atol=1e-9,dense_output=True)
tt=np.linspace(0,1000,400001); y1=s.sol(tt)[0]; pk=[tt[i] for i in range(1,len(tt)-1) if y1[i]>1e4 and y1[i]>y1[i-1] and y1[i]>=y1[i+1]]
P('ch01 csúcsok',np.round(pk,2),'periódus',np.round(np.diff(pk),2),'max',y1.max())
s45=solve_ivp(f,[0,20],[1,2,3],method='RK45'); sB=solve_ivp(f,[0,20],[1,2,3],method='BDF'); P('ch01 lépések t<20: RK45',len(s45.t),'BDF',len(sB.t))
# --- ch04 ragadozó–zsákmány Hopf
def rz(mu2):
    D,m1,KS,Sbe,Y1,Y2,KX=0.15,0.8,5,30,2,1.5,5
    x1=KX*D/(mu2-D); S=brentq(lambda S:D*(Sbe-S)-Y1*m1*S/(KS+S)*x1,1e-9,Sbe); x2=x1*(m1*S/(KS+S)-D)/(Y2*D)
    F=lambda y:np.array([D*(Sbe-y[0])-Y1*m1*y[0]/(KS+y[0])*y[1],-D*y[1]+m1*y[0]/(KS+y[0])*y[1]-Y2*mu2*y[1]/(KX+y[1])*y[2],-D*y[2]+mu2*y[1]/(KX+y[1])*y[2]])
    y0=np.array([S,x1,x2]); J=np.zeros((3,3))
    for i in range(3):
        h=1e-6; e=np.zeros(3); e[i]=h; J[:,i]=(F(y0+e)-F(y0-e))/(2*h)
    return y0,np.linalg.eigvals(J),F
P('ch04 Hopf mu2max=',brentq(lambda m:rz(m)[1].real.max(),0.36,0.40))
y0,ev,F=rz(0.40); s=solve_ivp(lambda t,y:F(y),[0,500],[30,1,1],rtol=1e-9,atol=1e-9,dense_output=True); x1=s.sol(np.linspace(350,500,5000))[1]; P('ch04 határciklus x1:',x1.min().round(2),x1.max().round(2))
# --- ch06 dimenziótlan PDE (vonalak módszere, BDF)
n=1500; L=30; h=L/n
def rhs(t,th):
    e=np.concatenate(([1.0],th,[th[-2]])); return (e[2:]-2*e[1:-1]+e[:-2])/h**2-th**2
s=solve_ivp(rhs,[0,3],np.zeros(n),method='BDF',rtol=1e-8,atol=1e-10,t_eval=[1,3])
jf=lambda th:-(-3*1+4*th[0]-th[1])/(2*h)
P('ch06 j(1)/jc=%.4f j(3)/jc=%.4f theta(1,3)=%.4f'%(jf(s.y[:,0]),jf(s.y[:,1]),s.y[int(round(1/h))-1,1]))
# --- ch07 azonosítás
t=np.array([0,.5,1,1.5,2,2.5,3,3.5,4,5,6,7,8,10,12.]); c=np.array([0,.32,.92,1.2,1.42,1.3,1.15,.9,.75,.4,.25,.09,.05,.01,0])
A=trapezoid(c,t); tm=trapezoid(t*c,t)/A; s2=trapezoid(t*t*c,t)/A-tm**2; P('ch07 A=%.4f t=%.4f s2=%.4f N=%.3f'%(A,tm,s2,tm**2/s2))
EN=lambda t,N,tau:np.exp((N-1)*np.log(np.maximum(t,1e-300)/(tau/N))-t/(tau/N)-gammaln(N))/(tau/N)
r=least_squares(lambda p:A*EN(t,3,p[0])-c,[3.0]); P('ch07 N=3 tau=%.4f SSE=%.4f'%(r.x[0],2*r.cost))
r=least_squares(lambda p:A*EN(t,p[0],p[1])-c,[3.0,3.0]); P('ch07 folytonos N=%.3f tau=%.4f SSE=%.4f'%(r.x[0],r.x[1],2*r.cost))
# --- ch08 Zwietering (k=2.5, cbe=1, tau=3)
for N in (1,3):
    ti=3/N; E=lambda t:EN(t,N,3.0)
    seg=quad(lambda t:E(t)/(1+2.5*t),0,np.inf)[0]
    surv=lambda t:np.exp(-t/ti)*sum((t/ti)**j/np.exp(gammaln(j+1)) for j in range(N))
    lam=lambda l:E(l)/surv(l)
    c0=brentq(lambda c:-2.5*c*c+lam(60.)*(1-c),0,1)      # dc/dλ=0 a "végtelenben":  0 = +k c^2 + Λ (c - cbe)
    s=solve_ivp(lambda l,c:2.5*c*c+lam(l)*(c-1),[60,0],[c0],rtol=1e-10,atol=1e-12)
    P('ch08 N=%d szegregált %.4f, max. kevert %.4f'%(N,seg,s.y[0,-1]))
P('ch08 f4 szegregált előkevert %.4f'%quad(lambda th:0.5/(1+2.5*th)*np.exp(-th),0,np.inf)[0])
# --- ch10 oldódás, magmodell
rho,M,cs,be,r0,V,m0=2000,0.1,1000,2e-5,5e-4,1.0,50.0; Nsz=m0/(rho*4/3*np.pi*r0**3)
ev=lambda t,r:r[0]-1e-9; ev.terminal=True
s=solve_ivp(lambda t,r:[-be*M/rho*(cs-(m0-Nsz*rho*4/3*np.pi*r[0]**3)/(M*V))],[0,5000],[r0],events=ev,rtol=1e-10,atol=1e-14); P('ch10 teljes oldódás t=%.1f'%s.t_events[0][0])
tf,th,tr=66.667,4166.667,500.0
tX=lambda X:tf*X+th*(1-3*(1-X)**(2/3)+2*(1-X))+tr*(1-(1-X)**(1/3)); P('ch10 X(1000 s)=%.4f'%brentq(lambda X:tX(X)-1000,0,1))
# --- ch16 kevert reaktor és buborékoszlop
G,pt,L_,H,k,pin=245.,13.6,24.4,126.6,2400.,0.21*13.6
def kevert(bL,om,eG):
    pki=lambda c:pin-(41.25+L_*c)*pt/G
    Vf=lambda c:27.5/(k*c*(1-eG))
    g=lambda c:bL*om*Vf(c)*(pki(c)/H-c)-(41.25+L_*c)
    c=brentq(g,1e-6,pki(0)/H*0.9999); return c*1e3,Vf(c),pki(c)
P('ch16 kevert: cA=%.2f mol/m3 V=%.2f m3 pki=%.3f'%kevert(4.14e-4*3600,2089,0.336))
P('ch16 kevert, merev buborék bL=1.257e-4: cA=%.2f V=%.2f pki=%.3f'%kevert(1.257e-4*3600,2089,0.336))
def oszlop(bL,om=782,eG=0.137,Q=np.pi):
    pki=lambda c:pin-(41.25+L_*c)*pt/G
    Z1=lambda c:G*H/(bL*om*Q*pt)*np.log((pin-H*c)/(pki(c)-H*c)); Z2=lambda c:27.5/(k*c*Q*(1-eG))
    cm=brentq(lambda c:pki(c)-H*c,0,0.01); c=brentq(lambda c:Z1(c)-Z2(c),1e-6,cm*(1-1e-9)); return c*1e3,Z2(c),Z2(c)*Q
P('ch16 oszlop: cA=%.2f Z=%.2f V=%.2f'%oszlop(1.257e-4*3600)); P('ch16 oszlop bL=4.14e-4: cA=%.2f Z=%.2f V=%.2f'%oszlop(4.14e-4*3600))
# --- ch17 szakaszos oldó–reakciós reaktor
VF,rF,mu,cpF,Mm,rsz,cpS,Dd,C,g,l0=1,1000,1e-3,4180,0.122,1270,1200,1e-9,0.6,9.81,1e-6
def beta(r):
    v=2*r**2*g*(rsz-rF)/(9*mu); Re=2*r*v*rF/mu; return (2+C*np.sqrt(Re)*(mu/(rF*Dd))**(1/3))*Dd/(2*r)
n=40; rk=np.linspace(40e-6,260e-6,n); w=np.exp(-(rk-150e-6)**2/(2*40e-6**2)); Ni=w/np.sum(w*rsz*4/3*np.pi*rk**3)*60
def rhs17(t,y):
    r=y[:n]; cA,cB,cC,T,TH=y[n:]; el=r>l0; rr=np.maximum(r,l0)
    cst=28*np.exp(-30e3/8.314*(1/T-1/298.15)); kk=1e-4*np.exp(-40e3/8.314*(1/T-1/298.15)); b=beta(rr)
    vr=-b*Mm*(cst-cA)/rsz*el; Ro=np.sum(Ni*4*np.pi*r**2*b*el)*(cst-cA); q=kk*cA*cB; mS=rsz*4/3*np.pi*np.sum(Ni*r**3*el)
    dT=(2000*(TH-T)+VF*q*60e3-Ro*30e3)/(VF*rF*cpF+mS*cpS); dTH=(1e-3*rF*cpF*(298.15-TH)+2000*(T-TH))/(0.1*rF*cpF)
    return np.concatenate((vr,[Ro/VF-q,-q,q,dT,dTH]))
te=np.linspace(0,3600,3601); s=solve_ivp(rhs17,[0,3600],np.concatenate((rk,[0,600,0,298.15,298.15])),method='RK45',rtol=1e-7,atol=1e-10,t_eval=te)
R=s.y[:n].T; el=R>l0; X=1-(R**3*el)@Ni*rsz*4/3*np.pi/60
P('ch17 Nt=%.4g 90%%: %d s, 99%%: %d s, Tmax=%.2f °C (t=%d), cAmax=%.2f (t=%d)'%(Ni.sum(),te[np.argmax(X>=.9)],te[np.argmax(X>=.99)],s.y[n+3].max()-273.15,te[s.y[n+3].argmax()],s.y[n].max(),te[s.y[n].argmax()]))
for tq in (0,300,600,900):
    r=R[tq]; e=el[tq]; m=np.sum(Ni[e]*r[e])/Ni[e].sum(); sd=np.sqrt(np.sum(Ni[e]*(r[e]-m)**2)/Ni[e].sum()); P('   ch17 t=%4d: élő osztály %d, átlag %.1f µm, szórás %.1f µm, terjedelem %.1f µm'%(tq,e.sum(),m*1e6,sd*1e6,(r[e].max()-r[e].min())*1e6))
P('   beta(50,100,150,200,250 µm)=',np.round(beta(np.array([50,100,150,200,250])*1e-6)*1e5,2),'e-5')
# --- ch18 TKE
taus=np.array([5,10,20.]); phi=np.array([.3,.4,.3])
unX=lambda tb:sum(p*(1-3*(tb/ta)+6*(tb/ta)**2-6*(tb/ta)**3*(1-np.exp(-ta/tb))) for p,ta in zip(phi,taus))
P('ch18 TKE X(8)=%.3f, t(99%%)=%.0f, t(95%%)=%.1f'%(1-unX(8),brentq(lambda t:unX(t)-.01,20,2000),brentq(lambda t:unX(t)-.05,5,500)))
# --- ch19 csörgedező ágy
def csorg(R=1.5e-3,bL=0.05,Lz=3.0,full=False):
    Hh,bS,eS,De,k_,K_,uG,uL=0.03,0.2,0.6,1e-9,0.05,0.01,0.02,0.002
    def f(z,y):
        cG,cO,cA=y; rs=k_*cA/(1+K_*cA); Ph=R*np.sqrt(rs/De); eta=3*(Ph/np.tanh(Ph)-1)/Ph**2; kr=eS*eta*rs; J=kr*bS*cO/(bS+kr)
        return [-bL*(Hh*cG-cO)/uG,(bL*(Hh*cG-cO)-J)/uL,-J/uL]
    s=solve_ivp(f,[0,Lz],[37,0,50],method='LSODA',rtol=1e-9,atol=1e-12,dense_output=True); return s if full else 1-s.y[2,-1]/50
P('ch19 X=%.3f, R=0,5 mm: %.3f, 2x bLaL: %.3f'%(csorg(),csorg(R=0.5e-3),csorg(bL=0.1)))
s=csorg(Lz=6,full=True); P('ch19 L(90%%)=%.2f m'%brentq(lambda z:1-s.sol(z)[2]/50-0.9,1,6))
# --- ch20 PMMA (QSSA)
Rg=1.987
def kin(T): a=lambda A,E:A*np.exp(-E/(Rg*T)); return a(4.51e17,29330.3),a(1.7712e9,4356.5),a(2.58372e13,17944.5),a(1.68228e12,15692.2),a(3.528e11,701.5)
def pm(T,I0=0.02,tau=None,tend=200):
    kd,kp,ktm,kts,ktd=kin(T)
    def f(t,y):
        I,Mn,S,m0,m1,m2=y; Ri=2*0.5*kd*I; l0=np.sqrt(Ri/ktd); Tt=ktm*Mn+kts*S; l1=(Ri+(kp*Mn+Tt)*l0)/(Tt+ktd*l0); l2=(Ri+kp*Mn*(2*l1+l0)+Tt*l0)/(Tt+ktd*l0)
        d=np.array([-kd*I,-(kp+ktm)*Mn*l0-kts*S*l0-Ri,-kts*S*l0,(Tt+ktd*l0)*l0,(Tt+ktd*l0)*l1,(Tt+ktd*l0)*l2])
        if tau: d+=(np.array([I0,4,6,0,0,0])-y)/tau
        return d
    if tau: s=solve_ivp(f,[0,15*tau],[I0,4,6,0,0,0],method='LSODA',rtol=1e-10,atol=1e-14); return s.y[:,-1]
    ev=lambda t,y:y[1]-0.04; ev.terminal=True
    s=solve_ivp(f,[0,tend],[I0,4,6,0,0,0],method='LSODA',rtol=1e-10,atol=1e-14,events=ev); return s.t[-1],s.y[:,-1]
for Tc in (50,60,70):
    t99,y=pm(Tc+273.15); P('ch20 %d °C: t99=%.2f h DPn=%.0f PDI=%.2f maradék I=%.1f%%'%(Tc,t99,y[4]/y[3],y[5]/y[4]/(y[4]/y[3]),100*y[0]/0.02))
y=pm(343.15,tau=18.79); P('ch20 TKE X=%.3f DPn=%.0f PDI=%.2f'%(1-y[1]/4,y[4]/y[3],y[5]*y[3]/y[4]**2))
t99,y=pm(343.15,I0=0.04); P('ch20 2x iniciátor: t99=%.2f DPn=%.0f'%(t99,y[4]/y[3]))
# --- ch21 metanolreaktor
def met(Tc=250,Pbar=150,FCO=3650.):
    T=Tc+273.15; Pp=Pbar*1e5; W=7900*np.pi*0.04**2/4*12*1775*0.6
    def f(w,F):
        CO,CO2,H2,H2O,Me=np.maximum(F,1e-12); p=Pp*np.array([CO,CO2,H2,H2O,Me])/F.sum(); pCO,pCO2,pH2,pH2O,pMe=p
        Th=1+3453.38*pH2O/pH2+1.578e-3*np.exp(2068.44/T)*np.sqrt(pH2)+6.62e-16*np.exp(14928.9/T)*pH2O
        r1=(1.07e-13*np.exp(4413.76/T)*pCO2*pH2-4.182e7*np.exp(-2645.97/T)*pMe*pH2O/pH2**2)/Th**3
        r2=(122*np.exp(-11398.24/T)*pCO2-1.1412*np.exp(-6624.98/T)*pCO*pH2O/pH2)/Th
        r1*=3600*W; r2*=3600*W      # kmol/h, xi=w/W
        return [r2,-r1-r2,-3*r1-r2,r1+r2,r1]
    s=solve_ivp(f,[0,1],[FCO,2920,29200,146,584],method='Radau',rtol=1e-9,atol=1e-6); return s.y[:,-1]
F=met(); P('ch21 ki:',np.round(F),'S=%.2f'%(F[4]/F[0]))
P('ch21 S tábla:'); 
for Pb in (50,90,150): P('   P=%d:'%Pb,' '.join('%.2f'%(lambda F:F[4]/F[0])(met(T,Pb)) for T in range(200,281,10)))
P('ch21 f5 S:',' '.join('%.2f'%(lambda F:F[4]/F[0])(met(FCO=x)) for x in (500,1000,2000,3650)))
# --- ch03 f5 enzim
for cE0 in (0.02,0.5):
    k1,k2,k3=100,20,10; t50=(0.3*np.log(2)+0.5)/(k3*cE0)
    s=solve_ivp(lambda t,y:[-k1*y[0]*(cE0-y[1])+k2*y[1],k1*y[0]*(cE0-y[1])-(k2+k3)*y[1]],[0,t50],[1,0],method='Radau',rtol=1e-10,atol=1e-12)
    P('ch03 f5 cE0=%.2f: t50=%.4f cS=%.4f cES=%.4f cP=%.4f'%(cE0,t50,s.y[0,-1],s.y[1,-1],1-s.y[0,-1]-s.y[1,-1]))
# --- A függelék: Monod-illesztés a táblázat adataira
D=np.arange(0.05,0.401,0.05); X=np.array([5.029,4.915,4.987,4.983,4.860,4.870,4.737,4.660]); S=np.array([.0233,.0480,.0909,.1293,.2080,.2850,.4993,.7520])
J=lambda q:np.sum((np.exp(q[2])*(10-np.exp(q[1])*D/(np.exp(q[0])-D))-X)**2)+np.sum((np.log(np.exp(q[1])*D/(np.exp(q[0])-D))-np.log(S))**2)
r=minimize(J,np.log([0.53,0.22,0.5]),method='Nelder-Mead',options=dict(xatol=1e-10,fatol=1e-14,maxiter=20000)); P('A függelék: mu_max, Ks, Y =',np.round(np.exp(r.x),4),' polinom:',np.round(np.polyfit(D,X,2),3))
