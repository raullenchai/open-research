V=zip
W='rec'
S=False
j=sorted
k=enumerate
R='r'
P=any
Q=list
K=dict
H=.0
G=int
I=max
D=None
E=len
C=round
B=range
A=sum
import base64 as T,itertools as X,json,lzma,math as J
from math import log2
from pathlib import Path
import model_bn254_v6 as M,descent_bn254_v6 as DESC,boot_dp as L
O=18,20,22
N=[D]
def d():
	if N[0]is D:
		C=1<<I(O);F=bytearray(b'\x01')*(C+1);F[:2]=b'\x00\x00'
		for A in B(2,G(C**.5)+1):
			if F[A]:F[A*A::A]=b'\x00'*((C-A*A)//A+1)
		J=Q(X.compress(B(C+1),F));K=[]
		for H in B(0,E(J),256):
			L=1
			for A in J[H:H+256]:L*=A
			K.append((L,J[H:H+256]))
		N[0]=K
	return N[0]
def tower_ok(u):
	C=36*u**4+36*u**3+24*u**2+6*u+1;H=M._pmul_h
	if C<5 or P(C%A==0 for A in B(2,G(C**.5)+1)):return S
	def I(a,e):
		A=[1,0,0,0,0,0]
		for B in bin(e)[2:]:
			A=H(A,A,C)
			if B=='1':A=H(A,a,C)
		return A
	F=[0,1,0,0,0,0]
	for O in B(3):
		F=I(F,C);K=[(F[A]-(1 if A==1 else 0))%C for A in B(6)];L=[A%C for A in M.H_COEFFS];A,D=L,K
		while P(D):
			while D and D[-1]==0:D=D[:-1]
			if not D:break
			while E(A)>=E(D)and P(A):
				N=A[-1]*pow(D[-1],-1,C)%C;J=E(A)-E(D);A=[(A[B]-N*D[B-J])%C if B>=J else A[B]for B in B(E(A))]
				while A and A[-1]==0:A=A[:-1]
			A,D=D,A
		if E(A)>1:return S
	return I([-((u+1)*B+(2 if A==0 else 0))%C for(A,B)in k(M.W_COEFFS)],(C**6-1)//2)==[C-1,0,0,0,0,0]
def o(j,u,sizes=D):
	R=sizes;S=L.ctx(u);f=L.lattice_e(S,j+1);T=set();F=[]
	for K in L.cands(f):
		if I(abs(A)for A in K[:6]).bit_length()>=128 or I(abs(A)for A in K[6:]).bit_length()>=160:continue
		B=L.ng(S,K)
		if B==0:continue
		g=B not in T;T.add(B)
		if g and M.is_ideal_primitive_oh(K[:6],K[6:]):F.append(B)
	if R is not D:R+=[log2(A)for A in F]
	U=1
	for B in F:U*=B
	V=[]
	for(h,i)in d():
		W=J.gcd(U,h)
		if W>1:V+=[A for A in i if W%A==0]
	X=[];Y=H
	for B in F:
		N=B;Z=1
		for G in V:
			if N%G==0:
				Z=G
				while N%G==0:
					N//=G
					if G<1<<16:Y+=log2(G)
		X.append(Z if N==1 else D)
	a=[]
	for b in O:c=[M.rho((log2(A)+DESC.ALPHA_G)/b)for A in F];P=A(1 for A in X if A is not D and A<1<<b);Q=A(c);e=(Q*Q-A(A*A for A in c))/2.;a.append([P,P*(P-1)//2,C(100*log2(Q)),C(100*log2(e))if e>0 else-10**9])
	return a+[[E(F),C(10*Y)]]
F=[D]
def Y(T):
	G=T['n'];F=E(O);D=[[[0,0,0,0]for A in B(F)]+[[0,0]]for A in B(G)]
	for C in B(F):
		for(A,H)in T['M%d'%C]:D[A][C][0]=H
		for(A,H)in T['C%d'%C]:D[A][C][1]=H
	for A in B(G):
		I=T['e2'][A];D[A][F-1][2]=I
		for C in B(F-1):D[A][C][2]=I+T['d%d'%C][A]
		for C in B(F):D[A][C][3]=T['g%d'%C][A]+2*D[A][C][2]
		D[A][F]=[T['K'][A],T['s'][A]]
	return K(p=T['p'],r=T[R],n=G,rec=D)
def Z(raw):
	L,T,G=lzma.decompress(__import__('model_bn254_v6').b94d(raw)).partition(b'\n');H=json.loads(L);D=0
	def F(n):
		nonlocal D;A=[]
		for H in B(n):
			C=E=0
			while 1:
				F=G[D];D+=1;C|=(F&127)<<E;E+=7
				if F<128:break
			A.append(C)
		return A
	for A in H.values():
		C=A.pop('_n');M=A.pop('_r')
		for(E,N,O)in A.pop('_c2'):
			if O:A[E]=[G[D+A]+N for A in B(C)];D+=C
			else:A[E]=[A>>1^-(A&1)for A in F(C)]
		A['g1']=[A['g0'][B]+A['dg1'][B]for B in B(C)];A['g2']=[A['g1'][B]+A['dg2'][B]for B in B(C)];A['d0']=[2*A['d1'][B]+A['dd0'][B]for B in B(C)];A['s']=[M*A['K'][B]+A['ds'][B]for B in B(C)]
		for(E,I)in A.pop('_s'):
			P=F(I);Q=F(I);J=0;K=[]
			for(R,S)in V(P,Q):J+=R;K.append([J,S])
			A[E]=K
	return H
def load():
	if F[0]is D:
		A={}
		for G in j(Path(__file__).resolve().parent.glob('boot_mini*.b85')):
			for(B,C)in Z(G.read_bytes()).items():
				if B in A:
					for(H,E)in C.items():
						if isinstance(E,Q):A[B][H]+=E
				else:A[B]=C
		F[0]={A:Y(B)for(A,B)in A.items()}
	return F[0]
def replay(u,js):F=load()[str(u)];B=[];D=[A for A in js if o(A,u,sizes=B)!=F[W][A]];return K(u=u,replayed=Q(js),mismatches=D,kept_norm_bits_min_mean_max=[C(min(B),2),C(A(B)/E(B),2),C(I(B),2)],ok=not D)
def a(k):
	if k>300:return k-1.96*J.sqrt(k),k+1.96*J.sqrt(k)
	def A(n,m):
		A=C=J.exp(-m)
		for D in B(1,n+1):A*=m/D;C+=A
		return C
	def C(f,lo,hi):
		for C in B(80):
			A=(lo+hi)/2
			if f(A):hi=A
			else:lo=A
		return(lo+hi)/2
	D=H if k==0 else C(lambda m:1-A(k-1,m)>=.025,H,3.*k+50);return D,C(lambda m:A(k,m)<=.025,H,3.*k+50)
def U(k,num,den,nl):B=A(den);D=A(num)/B;F,G=a(k);E=J.sqrt(A((A-D*B)**2 for(A,B)in V(num,den))/(nl-1)/nl)/(B/nl);return[C(min(F/B,D-1.96*E),4),C(I(G/B,D+1.96*E),4)]
def stats():
	X={};f=A(log2(A)/(A-1)for A in M._primes_upto(1<<16))
	for(Y,J)in j(load().items(),key=lambda t:G(t[0])):
		B=J[W];I=E(B);Z={}
		for(F,g)in k(O):L=[A[F][0]for A in B];N=[A[F][1]for A in B];P=[1 if A[F][0]>0 else 0 for A in B];S=[2.**(A[F][2]/1e2)for A in B];T=[2.**(A[F][3]/1e2)if A[F][3]>-10**8 else H for A in B];a=[A-B for(A,B)in V(S,T)];b,Q,c=A(S),A(T),A(a);Z[str(g)]=K(kept_smooth=A(L),model_sum=C(b,2),first_moment_ratio=C(A(L)/b,4),first_moment_ci95=U(A(L),L,S,I),lattices_hit=A(P),bonferroni_indep=C(c,2),lattice_ratio=C(A(P)/c,4),lattice_ci95=U(A(P),P,a,I),pairs=A(N),pairs_model=C(Q,2),kappa_hat=C(A(N)/Q,4)if Q>0 else D,kappa_ci95=U(A(N),N,T,I)if Q>0 else D)
		d=A(A[3][0]for A in B);e=A(A[3][1]for A in B)/1e1/d;X[Y]=K(lattices=I,classes_of_e=(J[R]-1)//2,exhaustive=I==(J[R]-1)//2,tower_ok=tower_ok(G(Y)),p=J['p'],kept=d,mean_s16=C(e,4),alpha_emp=C(f-e,4),by_L=Z)
	return X
def regen_stats(u,j0=0,n=60):
	import random as RND
	cx=L.ctx(u);cl=(cx[R]-1)//2;j0=max(0,G(j0));n=min(max(2,G(n)),60,cl);js=sorted(RND.Random(20261123+j0).sample(B(cl),n));recs=[o(A,u)for A in js];nl=E(recs);f=A(log2(A)/(A-1)for A in M._primes_upto(1<<16));Z={}
	for(F,g)in k(O):
		ll=[A[F][0]for A in recs];nn=[A[F][1]for A in recs];pp=[1 if A[F][0]>0 else 0 for A in recs];ss=[2.**(A[F][2]/1e2)for A in recs];tt=[2.**(A[F][3]/1e2)if A[F][3]>-10**8 else H for A in recs];aa=[A-B for(A,B)in V(ss,tt)];b,Q,c=A(ss),A(tt),A(aa);Z[str(g)]=K(kept_smooth=A(ll),model_sum=C(b,2),first_moment_ratio=C(A(ll)/b,4),first_moment_ci95=U(A(ll),ll,ss,nl),lattices_hit=A(pp),bonferroni_indep=C(c,2),lattice_ratio=C(A(pp)/c,4),lattice_ci95=U(A(pp),pp,aa,nl),pairs=A(nn),pairs_model=C(Q,2),kappa_hat=C(A(nn)/Q,4)if Q>0 else D,kappa_ci95=U(A(nn),nn,tt,nl)if Q>0 else D)
	d=A(A[3][0]for A in recs);em=A(A[3][1]for A in recs)/1e1/d
	return K(u=u,j0=j0,j_seed=20261123+j0,sampling='deterministic_uniform_e_classes',js=js,n=nl,lattices=nl,classes_of_e=cl,exhaustive=nl==cl,regenerated=True,tower_ok=tower_ok(u),p=cx['p'],kept=d,mean_s16=C(em,4),alpha_emp=C(f-em,4),by_L=Z)