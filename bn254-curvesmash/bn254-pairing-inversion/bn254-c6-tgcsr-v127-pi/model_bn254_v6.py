_A=1.;AI=reversed;BB=tuple;k=range;A2='0123456789abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ';C0='mem_1own';C4='log2_Ns_cap';C5='emitter_log2';C6='score_node_log2';C7='n_total';C8='nonprim_bins';AQ='bins_b62';C9='pool_quad';CA='descent';A3=AI;B1='n_nonprim_in';n='large';m='sieve';o='large_sf';t='sieve_sf';B3='bins';B4=complex;AV='t4_geom';A7=sorted;A8='n_prim_in';A9='GA';Y='large_geo';X='sieve_geo';z='EMB_ZK';q=enumerate;S='small';p=BB;d='x4';a=all;V=int;W=dict;U=abs;J=True;N=round;M=float;K=False;O=pow;H=sum;I=min;G=None;E=max;D=.0;B=len;A=_A;C=k;import base64 as AR,json,lzma as A4,math as T,random,sys;from math import log,log2,exp,sqrt,ceil,floor,pi,log1p,gamma;from fractions import Fraction as F;from decimal import Decimal as e,localcontext as AK;from collections import Counter;from array import array;from pathlib import Path;import descent_bn254_v6 as DESC;L=T.log(2.);Dl=.5772156649015329;h=2e4;U_BN254=0x44e992b44a6909f1;P_BN254=36*U_BN254**4+36*U_BN254**3+24*U_BN254**2+6*U_BN254+1;R_BN254=36*U_BN254**4+36*U_BN254**3+18*U_BN254**2+6*U_BN254+1;H_COEFFS=[3,-4,0,2,1,-2,1];W_COEFFS=[0,-2,-1,0,1,-1]
def AL(u=U_BN254):return[(u+1)*B+(2 if A==0 else 0)for(A,B)in q(W_COEFFS)]
G_LEAD_COEFFS=AL(U_BN254);SIGMA_NUM=[9,-4,-5,1,3,-2];ZK_NUM=[[3,0,0,0,0,0],[0,3,0,0,0,0],[9,-4,-5,1,3,-2],[0,2,1,-2,0,1],[6,1,-1,-1,3,-1],[-6,6,6,0,-3,3]];F_REC_COEFFS={8:[1,0,0,0,0,0],6:[8,-10,-5,0,5,-5],4:[30,-12,-6,0,6,-6],2:[-4,14,7,0,-7,7],0:[-5,4,2,0,-2,2]};CONTENT_BITS=D;Dm=.683542;ALPHA_F_RAW=-.995;ALPHA_G_RAW=-1.026+.08;j=G;Z=G;_P17_G_CACHE=G;rand_below=DESC.rand_below;AM={B:A for(A,B)in q(A2)}
def b62d(s):
	B=s.startswith('-');A=0
	for C in s[1:]if B else s:A=A*62+AM[C]
	return-A if B else A
AN=bytes((A-33)%256 for A in C(256))
def b94d(s):D=s[0]-33;A=s.translate(AN);F=V.to_bytes;E=b''.join(F((((((((((A[B]*94+A[B+1])*94+A[B+2])*94+A[B+3])*94+A[B+4])*94+A[B+5])*94+A[B+6])*94+A[B+7])*94+A[B+8])*94+A[B+9])*94+A[B+10],9,'big')for B in C(1,B(A),11));return E[:-D]if D else E
def load_data():
	K='after_by_set';L='abs_lens';M='bins_hdr';global j
	if j is G:
		V=Path(__file__).resolve().parent/'c6_data.b85';W,e,C=A4.decompress(b94d(V.read_bytes())).partition(b'\n');j=json.loads(W.decode());import boot_dp as N;D=N.load();D['off_hi']=E(B for A in D['rec']for B in A[3])/1e2+A;D['primes16']=list(_primes_upto(1<<16));D['ng_hi']=N.gate_norm_bits();j[CA]['boot_dp']=D;H=j[C9]
		if M in H and B3 not in H:
			B,X=H[M];Y=C[:B-1];Z=C[B-1:2*B-1];a=C[2*B-1:3*B-1];b=C[3*B-1:4*B-1];O=X;P=[]
			for F in k(B):
				if F:O+=Y[F-1]*50
				Q=a[F]|b[F]<<5;P.append([O/1e2,(Z[F]*50+42325)/1e2,Q,Q])
			H[B3]=P;I=j['adaptive_h5']
			if L in I and K not in I:
				R=I[L];S=sum(R);c=C[4*B-1:];d=[[c[B*S+A]for B in k(7)]for A in k(S)];J=0;T=[]
				for U in R:T.append(d[J:J+U]);J+=U
				I[K]=T
	return j
def A5(n):
	if not n:return'0'
	A=n<0;n=-n if A else n;B=[]
	while n:n,C=divmod(n,62);B.append(A2[C])
	return('-'if A else'')+''.join(AI(B))
def load_witnesses():
	global Z
	if Z is G:
		B=b94d((Path(__file__).resolve().parent/'c6_witnesses.b85').read_bytes());Z=json.loads(A4.decompress(B[28980:]).decode());A=V.from_bytes(B[:28980],'little');D=[];E=(1<<254)-1;F=(1<<113)-1;H=1<<112
		for K in C(24):I=[A5(A>>254*B&E)for B in C(6)];A>>=1524;J=[A5((A>>113*B&F)-H)for B in C(72)];A>>=8136;D.append([' '.join(I),' '.join(J)])
		Z['boot']=D
	return Z
C_HIT_LO=1.251;C_B1_ROW=32.7;C_B1C_ROW=21.15;C_SB_ENTER_X4=64.;Dn=3.5;Do=7.05;C_B2_INT_X4=2.84;DA=6.55;C_B2_BND_HIT=7.25;C_B2_BND_MISS=5.25;C_B2_BND1_HIT=5.25;C_B2_BND1_MISS=3.25;C_SCAN_ZERO=.208;Dp=167.;F0_67_ON=J;LA_MONT4_ON=J;DB=8;C_SCAN_G8=773./4096.;C_LIST_B1=5.78;C_LIST_B2=14.76;C_B1_ROW_RUN=4.13;P_B1_SPLIT=31.;N_SEC_B1A=423;K_RAD_B1A=256;S_B1A_SEC=.738;RUNS_B1A_SEC=359.;N_SEC_B1B=12;K_RAD_B1B=32;S_B1B_SEC=.89;RUNS_B1B_SEC=12.;S_SC_SEC=.718;Dq=_A;Dr=_A;B5=1;Ds=21.9;Dt=4.75;Du=2.75;Dv=.6;w=();B2_PREFIX_MULT=_A;B6=D;C_LAT_EMIT=4.935;C_LAT_APPLY=1.26;C_LAT_LEAF=C_LAT_EMIT+C_LAT_APPLY;B7=9.3;PT_ON=J;PT_FB_EXC=.065;PT_GLOBAL_IR=2.**40;DF=D;AS=46;B8=3e1*M(1<<59);Dw=47;l=M(0xa291ebe1c66e);CB=38;Dx=M(1<<CB);Dy=64;SC_GUARD_DELTA=.025;AT=8;Dz=D;C_LAT_LLL=2.**26.70;C_LAT_EXC=2.**25.79;PT_CERT_IR=65536.;PT_SPLIT=60.;PT_BUILD_IR=2.**27.57;PT_BUILD_IR_B=2.**25.16;F2_STAGE_ON=J;F2_B1=62.;F2_CAP=198;F2_KS2=1;F2_L1=50;F2_L2=51;QA_MAX=.85;QB_MAX=.85;B_A_SHELLS=2;K_B1_PREF=256;B1_PREF_COV=_A;_WKF=512./729.;x=125./27.;CC=8.;C_UNIT_5=5.87;C_GEN_1=42.;TG_CSR_ON=J;C_M4_TG=18.5;C_SCALE_TG=22.45;C_NORM_G=813e1;C_NORM_F=1666e1;C_SRT_G_LEAF=264e2;C_SB=68e3;D_=2.**23.45;E0=2.**22.12;A0=1.001;E1=2.;AU,AW,AX,r,s,AO,AE=8.5,12e2,504.,67108864,2.,3.,32768.;AY=69.75,119.,9e1,151.5,371.,139.25,271.5;u=512.;AZ,Aa,Ab,Ac,Ad=70368744177664.,56,33024.,67108864.,576;E2,E3=112.,84.;W_ROW=19.5;NU_SW_CAP=3.30e-07;NU_L_CAP=3.30e-07;NC27=2.30e-08;E4=.999998;K5_LLA=A;TEXC_REL=2.**-22;Ae=6.;LLA_ON=J;y=J;E5=J;SM_CRT_ON=J;CANON_EXACT_ON=J;K5_CAP=10.4;TAB_R_CAP=_A;E7=D;EA=112.;DS=28.;EC=97.;ED=4e1;CD=27e1;CE=.0078125;EE=2.**80;EF=2.**80;EG=2.**80;EH=2.**78;G2_OUTPUT_BOUND=69456896.;OP=W(lf=64.,lg=64.,exc=.0088,W=13.,p_min=19,p_cut=35.,p_mid=40.,p_lat=40.,lx2=64.,slack=86.,slack_b=G,w_sb=64,c_tail_z6=364.,margin=.005,work_allow=A);R=G
def A6(kmax=42,nt=280):
	with AK()as N:
		N.prec=220;I,O=e(0),e(1);F=[G,[O]+[I]*(nt-1)]
		for J in C(2,kmax+1):
			K,A=F[J-1],[I]*nt
			for D in C(nt-1):A[D+1]=(K[D]+D*A[D])/(J*(D+1))
			A[0]=K[0]-H(A[1:]);F.append(A)
		L=[G]
		for A in F[1:]:
			P=E(U(A)for A in A)
			while B(A)>1 and U(A[-1])<P*e('1e-18'):A=A[:-1]
			L.append(p(M(A)for A in A3(A)))
		return p(L)
A1={}
def rho(u):
	global R
	if u<=A:return A
	C=A1.get(u)
	if C is not G:return C
	if R is G:R=A6()
	E=V(u)
	if u>E:E+=1
	if E>=B(R):return D
	H=E-u;F=D
	for I in R[E]:F=F*H+I
	C=F if F>D else D
	if B(A1)<65536:A1[u]=C
	return C
b=G
def rho_tab_1024():
	global R,b
	if b is not G:return b
	if R is G:R=A6()
	F=R;B=[A]*1025
	for H in C(2,42):
		I=F[H]
		for J in C(1,1025):
			K=(1024-J)/1024.;E=D
			for L in I:E=E*K+L
			B.append(E if E>D else D)
	B.append(rho(41.+A/1024.));b=B;return B
def _rho_fast(u):
	if u<=A:return A
	D=rho_tab_1024();E=u*1024.;C=V(E)
	if C+1>=B(D):return rho(u)
	return D[C]+(E-C)*(D[C+1]-D[C])
def kappa_rho(u,t):A=rho(u);return rho(u-t)/A if A>D else D
def _primes_upto(n):
	B=bytearray(b'\x01')*(n+1);B[:2]=b'\x00\x00'
	for A in C(2,V(sqrt(n))+1):
		if B[A]:B[A*A::A]=b'\x00'*((n-A*A)//A+1)
	return[A for A in C(2,n+1)if B[A]]
def v(weights,normalizer,length):
	H=weights;J=T.sumprod;A=length;K=[A*H[A]for A in C(A,-1,-1)];G=[exp(-normalizer)]+[D]*A;B=1
	while B<=A and H[B]==D:B+=1
	F=A
	while F>=B and H[F]==D:F-=1
	if B>A:return G
	for E in C(B,A+1):I=0 if E<=F else E-F;G[E]=J(K[A-(E-I):A-B+1],G[I:E-B+1])/E
	return G
class Retention:
	def __init__(A,B_bits,X_bits,prime_min=2**14,step=.25,max_bits=600,tilt=.05,explicit_bits=14,power_terms=8,odd=1):
		c='_sf';d='_geo';U=tilt;W=prime_min;G=X_bits;O=B_bits;F=step;A.B,A.X,A.minimum,A.step=O,G,W,F;A.tilt,A.length=U,ceil(max_bits/F);A.names=S,X,Y,t,o;P={B:[D]*(A.length+1)for B in A.names};B=Counter();Q=I(M(explicit_bits),O)
		for e in _primes_upto(V(2**Q)-1)[odd:]:
			R=log2(e);f=N(R/F);T=exp(U*f*F-L*R);k=[(S,K)]if e<W else[((m if R<G else n)+d,K),((m if R<G else n)+c,J)]
			for(g,h)in k:
				B[g]+=log1p(T)if h else-log1p(-T);Z=T
				for a in C(1,A.length+1):
					i=a*f
					if i>A.length:break
					P[g][i]+=(-1 if h and a%2==0 else 1)*Z/a;Z*=T
					if Z<1e-25:break
		def b(left,right,pref):
			J=right;E=pref;G=left
			if G>=J:return
			H=F/4.;M=ceil((J-G)/H);H=(J-G)/M
			for V in C(M):
				K=G+(V+.5)*H;O=N(K/F)
				for D in C(1,power_terms+1):
					Q=D*O
					if Q>A.length:break
					I=exp(D*U*O*F-(D-1)*L*K)*H/(D*K)
					if I<1e-25:break
					W=-1 if D%2==0 else 1;X=((E,I),)if E==S else((E+d,I),(E+c,W*I))
					for(R,T)in X:B[R]+=T;P[R][Q]+=T
		j=log2(W);b(Q,I(j,O),S);b(E(Q,j),I(G,O),m);b(E(Q,G),O,n);A.weights,A.normalizers=P,{A:B[A]for A in A.names};l=[H(P[B][A]for B in(S,X,Y))for A in C(A.length+1)];A.denominator=v(l,H(B[A]for A in(S,X,Y)),A.length);A.selection_normalizer=exp(B[t]+B[o]-B[X]-B[Y]);A._c={};A._ac={}
	def co(A,k):
		if k not in A._c:A._c[k]=v(A.weights[k],A.normalizers[k],A.length)
		return A._c[k]
	def two(A,n,a,b=9**9,win=G,sf=K):
		E=win;a=I(a,n)
		if a<0 or b<0:return D
		F=n,b,E,sf
		if F not in A._c:
			if F[1:]not in A._c:
				O=A.step;P=A.co(S);L=I(A.length,2048);H=[D]*(L+1);M=L
				while M>0 and P[M]<1e-22:M-=1
				for(N,Q)in q(A.co(o if sf else Y)[:I(b,L)+1]):
					if Q>1e-22 and(E is G or N*O<=E[2]or any(A.X*B-E[2]<=N*O<=E[1]*B+E[2]for B in C(1,E[0]+1))):
						for J in C(I(L-N,M)+1):H[N+J]+=Q*P[J]
				A._c[F[1:]]=H
			H=A._c[F[1:]];T=A.co(t if sf else X);K=array('d');J=D
			for R in C(I(n,B(H)-1)+1):J+=H[R]*T[n-R];K.append(J)
			A._c[F]=K
		K=A._c[F];return K[I(a,B(K)-1)]
	def cap(A,nb):return floor(ceil(nb)/log2(A.minimum))
	def at(B,nb,sl,sb=G):
		F=nb,sl,sb;C=B._ac.get(F)
		if C is not G:return C
		H=N(nb/B.step);K=(B.cap(nb)+1)/16.;L=B.selection_normalizer*B.two(H,floor((sl-K)/B.step),9**9 if sb is G else floor((sb-K-.125)/B.step),G,J)/B.denominator[H];C=E(D,I(A,L));B._ac[F]=C;return C
	def survivor_upper(A,nb,sl,ex=D,sb=G,lb=G,kmax=4):B=N(nb/A.step);C=floor((sl+ex)/A.step);return(A.two(B,C)if sb is G else A.two(B,C,floor((sb+.25)/A.step),(kmax,lb,(A.cap(nb)+2)/16.+.25)))/A.denominator[B]
def P(a):
	while B(a)>1 and a[-1]==0:a.pop()
	return a
def f(a,b,mod):
	D=B(a);E=B(b);A=[0]*(D+E-1)
	for F in C(D):
		G=a[F]
		if G:
			for H in C(E):
				I=b[H]
				if I:A[F+H]+=G*I
	A=[A%mod for A in A]
	while B(A)>1 and A[-1]==0:A.pop()
	return A
def _pmod(a,b,mod):
	A=mod;a=[B%A for B in a];D=B(a)
	while D>1 and a[-1]==0:a.pop();D-=1
	E=B(b)
	while E>1 and b[E-1]%A==0:E-=1
	if D<E:return a
	G=b[E-1]%A;H=1 if G==1 else O(G,-1,A);I=E-1;K=[b[B]%A for B in C(I)]
	while D>=E and not(D==1 and a[0]==0):
		L=D-E;F=a.pop()%A;D-=1
		if H!=1:F=F*H%A
		if F:
			for J in C(I):a[L+J]-=F*K[J]
		while D>1 and a[-1]%A==0:a.pop();D-=1
	if not a:return[0]
	a=[B%A for B in a]
	while B(a)>1 and a[-1]==0:a.pop()
	return a
def g(a,b,mod):
	A=mod;a=P([B%A for B in a]);b=P([B%A for B in b]);G=[0]*E(1,B(a)-B(b)+1);I=O(b[-1],-1,A)
	while B(a)>=B(b)and not(B(a)==1 and a[0]==0):
		D=B(a)-B(b);H=a[-1]*I%A;G[D]=H
		for F in C(B(b)):a[D+F]=(a[D+F]-H*b[F])%A
		P(a)
	return P(G),a
def _pgcd(a,b,mod):
	A=mod;a=P([B%A for B in a]);b=P([B%A for B in b])
	while not(B(b)==1 and b[0]==0):a,b=b,_pmod(a,b,A)
	C=O(a[-1],-1,A);return[B*C%A for B in a]
def _ppowmod(base,e,m,mod):
	E=base;A=mod
	if B(m)==7 and B(E)<=6 and m[6]%A==1 and m[5]%A==A-2 and m[4]%A==1 and m[3]%A==2 and m[2]%A==0 and m[1]%A==A-4 and m[0]%A==3:return P(_ppow_h(E,e,A))
	if B(m)==3 and m[2]%A==1:
		K,L=-m[0]%A,-m[1]%A;F,G=1,0;C,D=E[0]%A if E else 0,E[1]%A if B(E)>1 else 0
		while e>0:
			if e&1:Q=G*D;F,G=(F*C+Q*K)%A,(F*D+G*C+Q*L)%A
			Q=D*D;C,D=(C*C+Q*K)%A,(2*C*D+Q*L)%A;e>>=1
		return[F,G]if G else[F]
	if B(m)==4 and m[3]%A==1:
		K,L,S=-m[0]%A,-m[1]%A,-m[2]%A;F,G,R=1,0,0;C,D,I=E[0]%A if E else 0,E[1]%A if B(E)>1 else 0,E[2]%A if B(E)>2 else 0
		while e>0:
			if e&1:M=R*I;N=G*I+R*D+M*S;F,G,R=(F*C+N*K)%A,(F*D+G*C+M*K+N*L)%A,(F*I+G*D+R*C+M*L+N*S)%A
			M=I*I;N=2*D*I+M*S;C,D,I=(C*C+N*K)%A,(2*C*D+M*K+N*L)%A,(2*C*I+D*D+M*L+N*S)%A;e>>=1
		return P([F,G,R])
	if B(m)>=5 and m[-1]%A==1:
		J=B(m)-1;V=[-m[B]%A for B in k(J)];H=_pmod(E,m,A);H+=[0]*(J-B(H));O=[1]+[0]*(J-1);T=k(J);W=k(2*J-2,J-1,-1)
		def U(u,v):
			C=[0]*(2*J-1)
			for D in T:
				if u[D]:
					for B in T:C[D+B]+=u[D]*v[B]
			for E in W:
				F=C[E]%A
				if F:
					for B in T:C[E-J+B]+=F*V[B]
			return[C[B]%A for B in T]
		while e:
			if e&1:O=U(O,H)
			e>>=1
			if e:H=U(H,H)
		return P(O)
	O=[1];H=_pmod(E,m,A)
	while e>0:
		if e&1:O=_pmod(f(O,H,A),m,A)
		e>>=1
		if e:H=_pmod(f(H,H,A),m,A)
	return O
def i(f,mod):
	A=mod;f=P([B%A for B in f]);L=O(f[-1],-1,A);f=[B*L%A for B in f];M=[B*f[B]%A for B in C(1,B(f))]
	if B(_pgcd(f,M,A))!=1:return
	H=[];F=[0,1];D=f[:];G=1
	while B(D)-1>=2*G:
		F=_ppowmod(F,A,D,A);I=F[:]+[0]*E(0,2-B(F));I[1]=(I[1]-1)%A;J=_pgcd(I,D,A);K=B(J)-1
		if K>0:H.extend([G]*(K//G));D,N=g(D,J,A);F=_pmod(F,D,A)
		G+=1
	if B(D)-1>0:H.append(B(D)-1)
	return A7(H)
def _roots_mod(f,mod):
	A=mod;K=random.Random(12345);f=P([B%A for B in f]);L=O(f[-1],-1,A);f=[B*L%A for B in f];M=B(f)<=7 and _pmod(H_COEFFS,f,A)==[0];H,D=[],[f]
	while D:
		C=D.pop();E=B(C)-1
		if E==0:continue
		if E==1:H.append(-C[0]%A);continue
		while J:
			I=rand_below(K.getrandbits,A)
			if M and 4<=E<=5:F=_pmod(_ppow_h([I,1],(A-1)//2,A),C,A)
			else:F=_ppowmod([I,1],(A-1)//2,C,A)
			F[0]=(F[0]-1)%A;G=_pgcd(F,C,A)
			if 0<B(G)-1<E:N,Q=g(C,G,A);D.append(G);D.append(N);break
	return A7(H)
def _brent(n):
	if n&1==0:return 2
	L=T.gcd
	for H in(1,2,3,5,7,11,13):
		A,I,B,F,K=2,32,1,1,1
		while B==1:
			D=A
			for M in C(F):A=(A*A+H)%n
			G=0
			while G<F and B==1:
				E=A;N=I if I<F-G else F-G
				for M in C(N):A=(A*A+H)%n;K=K*(D-A if D>A else A-D)%n
				B=L(K,n);G+=I
			F<<=1
		if B==n:
			while J:
				E=(E*E+H)%n;B=L(D-E if D>E else E-D,n)
				if B>1:break
		if 1<B<n:return B
	return n
def _isp(n):
	if n<2:return K
	if n<=53:return n in(2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53)
	if T.gcd(n,0x1c443f2f861d29c3a)!=1:return K
	B,D=n-1,0
	while B%2==0:B>>=1;D+=1
	for E in(2,7,61)if n<4759123141 else(2,325,9375,28178,450775,9780504,1795265022):
		if E%n==0:continue
		A=O(E,B,n)
		if A in(1,n-1):continue
		for F in C(D-1):
			A=A*A%n
			if A==n-1:break
		else:return K
	return J
AP={A:(1<<A,1<<A-1,(1<<A)-1,A,2*A,3*A,4*A,5*A)for A in(32,44,88)}
def _mh_k(a,b,S=44):
	B,F,G,C,Q,R,T,U=AP[S];A=(a[0]+(a[1]<<C)+(a[2]<<Q)+(a[3]<<R)+(a[4]<<T)+(a[5]<<U))*(b[0]+(b[1]<<C)+(b[2]<<Q)+(b[3]<<R)+(b[4]<<T)+(b[5]<<U));P=A&G
	if P>=F:P-=B;A+=B
	A>>=C;N=A&G
	if N>=F:N-=B;A+=B
	A>>=C;O=A&G
	if O>=F:O-=B;A+=B
	A>>=C;L=A&G
	if L>=F:L-=B;A+=B
	A>>=C;J=A&G
	if J>=F:J-=B;A+=B
	A>>=C;K=A&G
	if K>=F:K-=B;A+=B
	A>>=C;D=A&G
	if D>=F:D-=B;A+=B
	A>>=C;E=A&G
	if E>=F:E-=B;A+=B
	A>>=C;H=A&G
	if H>=F:H-=B;A+=B
	A>>=C;I=A&G
	if I>=F:I-=B;A+=B
	M=A>>C
	if M:I+=2*M;H-=M;E-=2*M;K+=4*M;J-=3*M
	if I:H+=2*I;E-=I;D-=2*I;J+=4*I;L-=3*I
	if H:E+=2*H;D-=H;K-=2*H;L+=4*H;O-=3*H
	if E:D+=2*E;K-=E;J-=2*E;O+=4*E;N-=3*E
	if D:K+=2*D;J-=D;L-=2*D;N+=4*D;P-=3*D
	return P,N,O,L,J,K
def _mh_int(a,b):
	E,F,G,H,I,J=a;K,L,M,N,O,P=b;W=E*K;U=E*L+F*K;V=E*M+F*L+G*K;T=E*N+F*M+G*L+H*K;R=E*O+F*N+G*M+H*L+I*K;S=E*P+F*O+G*N+H*M+I*L+J*K;A=F*P+G*O+H*N+I*M+J*L;B=G*P+H*O+I*N+J*M;C=H*P+I*O+J*N;D=I*P+J*O;Q=J*P
	if Q:D+=2*Q;C-=Q;B-=2*Q;S+=4*Q;R-=3*Q
	if D:C+=2*D;B-=D;A-=2*D;R+=4*D;T-=3*D
	if C:B+=2*C;A-=C;S-=2*C;T+=4*C;V-=3*C
	if B:A+=2*B;S-=B;R-=2*B;V+=4*B;U-=3*B
	if A:S+=2*A;R-=A;T-=2*A;U+=4*A;W-=3*A
	return W,U,V,T,R,S
def _pmul_h(a,b,mod):return[A%mod for A in _mh_int(a,b)]
def _ppow_h(a,e,mod):
	A=mod
	if e>0 and B(a)>=2 and a[0]==0 and a[1]==1 and not any(a[2:]):
		D,E,F,G,H,I=0,1,0,0,0,0
		for X in bin(e)[3:]:
			W=D*D;T=2*D*E;U=2*D*F+E*E;R=2*(D*G+E*F);O=2*(D*H+E*G)+F*F;P=2*(D*I+E*H+F*G);J=2*(E*I+F*H)+G*G;K=2*(F*I+G*H);L=2*G*I+H*H;M=2*H*I;N=I*I
			if N:M+=2*N;L-=N;K-=2*N;P+=4*N;O-=3*N
			if M:L+=2*M;K-=M;J-=2*M;O+=4*M;R-=3*M
			if L:K+=2*L;J-=L;P-=2*L;R+=4*L;U-=3*L
			if K:J+=2*K;P-=K;O-=2*K;U+=4*K;T-=3*K
			if J:P+=2*J;O-=J;R-=2*J;T+=4*J;W-=3*J
			D,E,F,G,H,I=W%A,T%A,U%A,R%A,O%A,P%A
			if X=='1':Q=I;D,E,F,G,H,I=-3*Q%A,(D+4*Q)%A,E,(F-2*Q)%A,(G-Q)%A,(H+2*Q)%A
		return[D,E,F,G,H,I]
	V=[1,0,0,0,0,0];S=[a[C]%A if C<B(a)else 0 for C in C(6)]
	while e>0:
		if e&1:V=_pmul_h(V,S,A)
		S=_pmul_h(S,S,A);e>>=1
	return V
def _pinv_h(a,mod):
	A=mod;G,D=[B%A for B in H_COEFFS],P([B%A for B in a]);F,H=[0],[1]
	while not(B(D)==1 and D[0]==0):J,K=g(G,D,A);I=f(J,H,A);L=E(B(F),B(I));M=P([((F[C]if C<B(F)else 0)-(I[C]if C<B(I)else 0))%A for C in C(L)]);G,D,F,H=D,K,H,M
	N=O(G[0],-1,A);return([B*N%A for B in F]+[0]*6)[:6]
def _norm_Kh_exact(coeffs_int):
	B=[[F(0)]*6 for A in C(6)];G=[F(A)for A in coeffs_int]
	for A in C(6):
		for D in C(6):B[D][A]=G[D]
		L=G[5];J=[F(0)]+G[:5]
		for E in C(6):J[E]-=L*H_COEFFS[E]
		G=J
	H=F(1)
	for A in C(6):
		I=next(C for C in C(A,6)if B[C][A]!=0)
		if I!=A:B[A],B[I]=B[I],B[A];H=-H
		K=B[A][A];H*=K
		for D in C(A+1,6):
			if B[D][A]!=0:
				M=B[D][A]/K
				for E in C(A,6):B[D][E]-=M*B[A][E]
	return V(H)
def _pmul_h_q(a,b):
	A=[F(0)]*11
	for E in C(6):
		for B in C(6):A[E+B]+=a[E]*b[B]
	for D in C(10,5,-1):
		G=A[D]
		if G:
			A[D]=F(0)
			for B in C(6):A[D-6+B]-=G*H_COEFFS[B]
	return A[:6]
def verify_tower_algebra_and_crt():
	k=O(P_BN254,12,R_BN254)==1 and O(P_BN254,6,R_BN254)!=1 and O(P_BN254,4,R_BN254)!=1;P=[0,1,0,0,0,0];AT=O(3,-1,P_BN254);AU=[A*AT%P_BN254 for A in SIGMA_NUM];AW=_ppow_h(P,P_BN254,P_BN254);l=_ppow_h(AW,P_BN254,P_BN254);m=_ppow_h(l,P_BN254,P_BN254);n=_ppow_h(m,P_BN254,P_BN254);AX=_ppow_h(_ppow_h(n,P_BN254,P_BN254),P_BN254,P_BN254);o=AX==P and l!=P and m!=P;AY=n==AU;p=[F(A,3)for A in SIGMA_NUM];V=[[F(1)]+[F(0)]*5,p]
	for _ in C(4):V.append(_pmul_h_q(V[-1],p))
	AZ=[H(W_COEFFS[A]*V[A][B]for A in C(6))for B in C(6)];q=AZ==[F(A)for A in W_COEFFS];r=[-A%P_BN254 for A in G_LEAD_COEFFS];Aa=_ppow_h(r,(P_BN254-1)//2,P_BN254);X,Q=Aa,[1,0,0,0,0,0];s=t=G
	for u in C(10):
		Q=_pmul_h(Q,X,P_BN254)
		if u==5:s=Q[:]
		if u==9:t=Q[:]
		X=_ppow_h(X,P_BN254,P_BN254)
	v=[P_BN254-1,0,0,0,0,0];w=s==v;x=AY and t==v;A=O(P_BN254,10,R_BN254);Ab=36*U_BN254**3+18*U_BN254**2+6*U_BN254+2;y=A==Ab and(A*A-A+1)%R_BN254==0 and(O(A,3,R_BN254)+1)%R_BN254==0;Ac=_pinv_h(r,P_BN254);Y=[0]*6;Z=[1,0,0,0,0,0]
	for b in(0,2,4,6,8):Ad=_pmul_h([A%P_BN254 for A in F_REC_COEFFS[b]],Z,P_BN254);Y=[(A+B)%P_BN254 for(A,B)in zip(Y,Ad)];Z=_pmul_h(Z,Ac,P_BN254)
	z=a(A==0 for A in Y);A0,A1,A2=U(_norm_Kh_exact(W_COEFFS)),U(_norm_Kh_exact(F_REC_COEFFS[8])),U(_norm_Kh_exact(F_REC_COEFFS[0]));A4=i(H_COEFFS,R_BN254);A5=_roots_mod(H_COEFFS,R_BN254);c,d=[],[]
	for A6 in A5:
		Ae=H(W_COEFFS[A]*O(A6,A,R_BN254)for A in C(6))%R_BN254;c.append(i([1,0,((U_BN254+1)*Ae+2)%R_BN254],R_BN254));A7=[0]*9
		for(b,Af)in F_REC_COEFFS.items():A7[b]=H(Af[A]*O(A6,A,R_BN254)for A in C(6))%R_BN254
		d.append(i(A7,R_BN254))
	A8=A4==[1,1,1,1,1,1]and B(A5)==6 and T.gcd(U(_norm_Kh_exact(G_LEAD_COEFFS)),R_BN254)==1 and a(A==[1,1]for A in c)and a(A==[2,2,2,2]for A in d);e=load_data()[AV];AA=e['SMAT']
	def AB(G):return E(U(H(AA[D][A]*G[D][E]*AA[E][B]for D in C(6)for E in C(6))-G[A][B])for A in C(6)for B in C(6))
	AC,AD=AB(e[A9]),AB(e['GB']);AE=T.gcd(R_BN254,O(P_BN254,6,R_BN254)-1)==1;AF=[(17*A+3)%P_BN254 for A in C(6)];AG=[(29*A+11)%P_BN254 for A in C(6)];f=[(7*A+5)%P_BN254 for A in C(6)];AH=_pinv_h(AF,P_BN254);Ag=_pmul_h(AG,AH,P_BN254);Ah=_pmul_h(Ag,f,P_BN254);AI=_pmul_h(f,AH,P_BN254);AJ=_pmul_h(AI,AF,P_BN254)==f and _pmul_h(AI,AG,P_BN254)==Ah
	def Ai(n):
		B,D=n-1,0
		while B%2==0:B//=2;D+=1
		for E in(2,325,9375,28178,450775,9780504,1795265022):
			if E%n==0:continue
			A=O(E,B,n)
			if A in(1,n-1):continue
			for F in C(D-1):
				A=A*A%n
				if A==n-1:break
			else:return K
		return J
	R=1
	for Aj in NTT3_PRIMES:R*=Aj
	def Ak(p):
		B=(1<<64)-1;N=O(1<<64,2,p);I=-O(p,-1,1<<64)&B;D=random.Random(p&4294967295);L=[(p-1,p-1),(p-2,p-2),(2*p-1,2*p-1),(p-1,2*p-1),(0,p-1),(1,p-2)]+[(D.randrange(2*p),D.randrange(2*p))for A in C(32)]
		for(E,F)in L:
			G=E*F;M=(G&B)*I&B;H=G+M*p
			if H>=1<<128:return K
			A=H>>64
			if A>=2*p:return K
			if A>=p:A-=p
			if A!=E*F*O(1<<64,-1,p)%p:return K
		return J
	AK=a(Ak(A)for A in NTT3_PRIMES)
	def Al(p):
		I=(1<<64)-1;F=random.Random((p^21930)&4294967295)
		for N in C(64):
			B=F.randrange(p);D=F.randrange(p);E=F.randrange(p);L=(E<<64)//p;M=D*L>>64;A=D*E-M*p&I
			if A>=2*p:return K
			if A>=p:A-=p
			G=B+A
			if G>=p:G-=p
			H=B-A
			if H<0:H+=p
			if G!=(B+D*E)%p or H!=(B-D*E)%p:return K
		return J
	AL=a(Al(A)for A in NTT3_PRIMES);M,D,L=NTT3_PRIMES;AM=O(M,-1,D);AN=O(M*D%L,-1,L);g=random.Random(20261120);h=J
	for _ in C(32):
		S=g.randrange(R);AO,Am,An=S%M,S%D,S%L;Ao=(Am-AO)%D*AM%D;AP=AO+Ao*M;Ap=(An-AP%L)%L*AN%L;Aq=AP+Ap*M*D
		if Aq!=S:h=K
	def j(arr,w_root,p,inv=K):
		r=w_root;L=B(arr);A=2*p;A4=(1<<64)-1;i=O(r,-1,p)if inv else r
		def M(v,w,wp):
			C=v*wp>>64;B=v*w-C*p&A4
			if B>=A:return-1
			return B
		T=L;a=[]
		if T%3==0:a.append(3);T//=3
		while T%4==0:a.append(4);T//=4
		if T==2:a.append(2);T//=2
		F=[0]*L
		for s in C(L):
			t=s;j=0
			for S in A3(a):j=j*S+t%S;t//=S
			F[j]=arr[s]%p
		u=O(i,L//4,p);A5=(u<<64)//p;b=O(i,L//3,p)if L%3==0 else 1;v=(b<<64)//p;k=b*b%p;w=(k<<64)//p;U=1
		for S in a:
			H=U;U*=S;l=O(i,L//U,p);D=1;V=[]
			if S==4:
				for x in C(H):P=D*D%p;h=P*D%p;V.append((D,(D<<64)//p,P,(P<<64)//p,h,(h<<64)//p));D=D*l%p
				for G in C(0,L,U):
					for E in C(H):
						D,c,P,m,h,A6=V[E];W=F[G+E];Q=M(F[G+E+H],D,c);R=M(F[G+E+2*H],P,m);n=M(F[G+E+3*H],h,A6)
						if Q<0 or R<0 or n<0:return
						X=W+R;X=X-A if X>=A else X;Y=W+A-R;Y=Y-A if Y>=A else Y;Z=Q+n;Z=Z-A if Z>=A else Z;o=M(Q+A-n,u,A5)
						if o<0:return
						J=X+Z;J=J-A if J>=A else J;N=X+A-Z;N=N-A if N>=A else N;K=Y+o;K=K-A if K>=A else K;d=Y+A-o;d=d-A if d>=A else d;F[G+E],F[G+E+H],F[G+E+2*H],F[G+E+3*H]=J,K,N,d
			elif S==2:
				for x in C(H):V.append((D,(D<<64)//p));D=D*l%p
				for G in C(0,L,U):
					for E in C(H):
						D,c=V[E];y=F[G+E];q=M(F[G+E+H],D,c)
						if q<0:return
						J=y+q;J=J-A if J>=A else J;K=y+A-q;K=K-A if K>=A else K;F[G+E],F[G+E+H]=J,K
			else:
				for x in C(H):P=D*D%p;V.append((D,(D<<64)//p,P,(P<<64)//p));D=D*l%p
				for G in C(0,L,U):
					for E in C(H):
						D,c,P,m=V[E];W=F[G+E];Q=M(F[G+E+H],D,c);R=M(F[G+E+2*H],P,m)
						if Q<0 or R<0:return
						e=Q+R;e=e-A if e>=A else e;J=W+e;J=J-A if J>=A else J;z=M(Q,b,v);A0=M(R,k,w);A1=M(Q,k,w);A2=M(R,b,v)
						if I(z,A0,A1,A2)<0:return
						f=z+A0;f=f-A if f>=A else f;K=W+f;K=K-A if K>=A else K;g=A1+A2;g=g-A if g>=A else g;N=W+g;N=N-A if N>=A else N;F[G+E],F[G+E+H],F[G+E+2*H]=J,K,N
		if inv:A7=O(L,-1,p);return[A*A7%p for A in F]
		return[A%p for A in F]
	def AQ(n_len):
		A=n_len;N=[g.randrange(1<<64)for A in C(A//2)]+[0]*(A-A//2);P=[g.randrange(1<<64)for A in C(A//2)]+[0]*(A-A//2);Q=[0]*A
		for E in C(A//2):
			for R in C(A//2):Q[E+R]+=N[E]*P[R]
		F=[]
		for B in NTT3_PRIMES:
			H=2
			while O(H,(B-1)//2,B)==1 or(B-1)%3==0 and O(H,(B-1)//3,B)==1:H+=1
			I=O(H,(B-1)//A,B);S=j(N,I,B,K);T=j(P,I,B,K)
			if S is G or T is G:return K
			X=[S[A]*T[A]%B for A in C(A)];U=j(X,I,B,J)
			if U is G:return K
			F.append(U)
		for E in C(A):
			V,Y,Z=F[0][E],F[1][E],F[2][E];a=(Y-V)%D*AM%D;W=V+a*M;b=(Z-W%L)%L*AN%L
			if W+b*M*D!=Q[E]:return K
		return J
	AR=AQ(16)and AQ(32);AS=B(NTT3_PRIMES)==3 and a(5*A<1<<63 and(A-1)%(1<<53)==0 and Ai(A)for A in NTT3_PRIMES)and R>(1<<52)*((1<<64)-1)**2 and AK and AL and h and AR;Ar=k and o and w and x and q and y and z and A8 and AE and AJ and AS and A0==216 and A1==1 and A2==729 and AC<1e-10 and AD<1e-10;return W(ok=Ar,ord_r_p_12=k,h_irred_mod_p=o,g_rec_irred_mod_p6=w,tau_is_frob10=x,sigma_fixes_w_exact=q,chi_192bit_ok=y,f_rec_vanishes_at_inv_uw=z,gcd_r_p6_minus_1_is_1=AE,boot_identity_ok=AJ,ntt3_primes_verified=AS,ntt3_montgomery_no_carry_ok=AK,ntt3_shoup_butterfly_ok=AL,ntt3_garner_crt_ok=h,ntt3_r4_r3_shoup_conv_ok=AR,ntt3_prod_bits=N(log2(R),3),norm_w=A0,norm_f_lead=A1,norm_f_const=A2,mod_r_h_degs=A4,mod_r_g_degs=c,mod_r_f_degs=d,mod_r_crt_all_deg2_ok=A8,sigma_iso_err_Ga=AC,sigma_iso_err_Gb=AD)
def build_exact_int_geom(T4=G):
	D=T4
	if D is G:D=load_data()[AV]
	P,L,B=D[A9],D['UMATS'],D['SMAT']
	def A(A,B):return[[H(A[D][C]*B[C][E]for C in C(6))for E in C(6)]for D in C(6)]
	def I(A):return[[A[C][B]for C in C(6)]for B in C(6)]
	M=1<<16;E=[[N(P[A][B]*M)for B in C(6)]for A in C(6)]
	for J in C(6):
		for O in C(J+1,6):E[O][J]=E[J][O]
	K=A(B,B);Q=A(I(B),A(E,B));R=A(I(K),A(E,K));F=[[E[A][B]+Q[A][B]+R[A][B]for B in C(6)]for A in C(6)];assert A(I(B),A(F,B))==F;S=[[[A(I(B),A(F,B))[D][C]-F[D][C]for C in C(6)]for D in C(6)]for B in L];return F,S,L,B,K,3*M
def verify_exhaustive_fd(R2=5e1):
	A5=load_data()[AV];A6,Bi,Af,Bj,Bk,A7=build_exact_int_geom(A5)
	def Ag(M):return p(p(M[A])for A in C(6))
	from math import sumprod as A1;Ah,B8=Ag(Bj),Ag(Bk);B9=p(Ag(A)for A in Af)
	def A8(m,v):return A1(m[0],v),A1(m[1],v),A1(m[2],v),A1(m[3],v),A1(m[4],v),A1(m[5],v)
	def BA(Mat,v):
		D=0
		for A in C(6):
			B=v[A]
			if B:
				D+=Mat[A][A]*B*B
				for E in C(A+1,6):
					if v[E]:D+=2*Mat[A][E]*B*v[E]
		return D
	Ai=V(N(R2*A7));from fractions import Fraction as AK;from math import isqrt,lcm as BB;AA=[AK(0)]*6;r=[[AK(1 if A==B else 0)for B in C(6)]for A in C(6)]
	for P in C(6):
		g=AK(A6[P][P])-H(r[P][A]*r[P][A]*AA[A]for A in C(P));assert g>0;AA[P]=g
		for s in C(P+1,6):r[s][P]=(AK(A6[s][P])-H(r[s][A]*r[P][A]*AA[A]for A in C(P)))/g
	AL=[BB(*(r[B][A].denominator for B in C(A+1,6)))if A<5 else 1 for A in C(6)];Bl=[[V(r[B][A]*AL[A])for B in C(6)]for A in C(6)];BC=BB(*(AA[A].denominator*AL[A]**2 for A in C(6)));Bm=[V(AA[A]*(BC//AL[A]**2))for A in C(6)];AB,AM=[],[0]*6
	def BD(i,r):
		A=AL[i];D=Bm[i];B=H(Bl[i][A]*AM[A]for A in C(i+1,6));E=isqrt(r//D)
		for F in C((-B-E+A-1)//A,(-B+E)//A+1):
			AM[i]=F
			if i:BD(i-1,r-D*(F*A+B)**2)
			elif any(AM):AB.append(p(AM))
	BD(5,Ai*BC)
	def Bn(p):
		if(-p[0],-p[1],-p[2],-p[3],-p[4],-p[5])<p:return K
		for E in C(6):
			F=BA(Bi[E],p)
			if F<0:return K
			if F==0:
				D=A8(B9[E],p)
				for A in(D,A8(Ah,D),A8(B8,D)):
					G=-A[0],-A[1],-A[2],-A[3],-A[4],-A[5]
					if(G if G<A else A)<p:return K
		for I in(Ah,B8):
			B=A8(I,p);H=-B[0],-B[1],-B[2],-B[3],-B[4],-B[5]
			if(H if H<B else B)<p:return K
		return J
	Bo=set(AB);Aj=set();AC=[]
	for AN in AB:
		if AN in Aj:continue
		Ak=[AN];Al={AN};Aj.add(AN)
		while Ak:
			Bp=Ak.pop()
			for Bq in B9+(Ah,):
				X=A8(Bq,Bp)
				for AD in(X,(-X[0],-X[1],-X[2],-X[3],-X[4],-X[5])):
					if AD in Bo and AD not in Al:Al.add(AD);Aj.add(AD);Ak.append(AD)
		AC.append(Al)
	Am=An=Ao=0
	for Br in AC:
		P=H(1 for A in Br if Bn(A))
		if P==1:Am+=1
		elif P==0:An+=1
		else:Ao+=P-1
	BE=E(U(A6[A][B]/M(A7)-A5[A9][A][B])for A in C(6)for B in C(6))
	def BF(a,b):
		B=[0]*11
		for D in C(6):
			for A in C(6):B[D+A]+=a[D]*b[A]
		for E in C(10,5,-1):
			F=B[E]
			for A in C(6):B[E-6+A]-=F*H_COEFFS[A]
		return B[:6]
	def Bs(p):
		B,A=[],list(p)
		for G in C(6):
			B.append(A)
			if G<5:
				D=[0]+A[:5];E=A[5]
				if E:
					for F in C(6):D[F]-=E*H_COEFFS[F]
				A=D
		return H(B[A][A]for A in C(6))
	if _OHM_CACHE is G:is_ideal_primitive_oh([1,0,0,0,0,0],[0,1,0,0,0,0])
	Bt=_OHM_CACHE;Bu=a(BF(ZK_NUM[A],ZK_NUM[B])==[3*H(Bt[A][B][C]*ZK_NUM[C][D]for C in C(6))for D in C(6)]for A in C(6)for B in C(6));Bv=[[1,0,1,-1,-3,-3],[0,1,-1,0,-1,-1],[0,0,-1,1,1,3],[0,0,-1,-1,0,2],[0,0,1,0,1,-1],[0,0,0,1,1,2]];Bw=[[H(Bv[A][B]*ZK_NUM[A][D]for A in C(6))for D in C(6)]for B in C(6)]==[[3 if A==B else 0 for B in C(6)]for A in C(6)];BG=AJ([[Bs(BF(ZK_NUM[A],ZK_NUM[B]))//9 for B in C(6)]for A in C(6)])
	def t(a,p):
		A=[A%p for A in a]
		while B(A)>1 and A[-1]==0:A.pop()
		return A
	def AO(a,b):
		A=[0]*(B(a)+B(b)-1)
		for(C,D)in q(a):
			for(E,F)in q(b):A[C+E]+=D*F
		return A
	def Ap(a,b,p):
		a,b=t(a,p),t(b,p)
		while b!=[0]:
			A=a[:];D=O(b[-1],-1,p)
			while B(A)>=B(b)and A!=[0]:
				G=A[-1]*D%p;F=B(A)-B(b)
				for E in C(B(b)):A[F+E]=(A[F+E]-G*b[E])%p
				A=t(A,p)
			a,b=b,A
		D=O(a[-1],-1,p);return[A*D%p for A in a]
	Aq=[1,0,1,1];BH=AO(Aq,Aq);Bx=t(BH,2)==t(H_COEFFS,2)and Ap(Aq,[(H_COEFFS[A]-BH[A])//2 for A in C(7)],2)==[1];AP=[14,6,18,1];AQ=[6,1];BI=AO(AO(AQ,AQ),AO(AQ,AP));By=t(BI,19)==t(H_COEFFS,19)and Ap(AP,[A*AP[A]for A in C(1,4)],19)==[1]and H(AP[A]*O(13,A,19)for A in C(4))%19!=0 and Ap(AQ,[(H_COEFFS[A]-BI[A])//19 for A in C(7)],19)==[1];Ar=Bu and Bw and BG==-2**9*19**2 and Bx and By;from decimal import Decimal as D,Context as BJ,ROUND_FLOOR as Bz,ROUND_CEILING as BK;j,h=BJ(prec=55,rounding=Bz),BJ(prec=55,rounding=BK);k,c,Y,B_,Q,T,AR,BL=j.add,h.add,j.subtract,h.subtract,j.multiply,h.multiply,j.divide,h.divide;A=lambda x:(D(x),D(x));R=lambda a,b:(k(a[0],b[0]),c(a[1],b[1]));Z=lambda a,b:(Y(a[0],b[1]),B_(a[1],b[0]));L=lambda a,b:(I(Q(A,B)for A in a for B in b),E(T(A,B)for A in a for B in b));d=lambda a:(D(0),E(T(a[0],a[0]),T(a[1],a[1])))if a[0]<=0<=a[1]else(Q(a[0],a[0]),T(a[1],a[1]))if a[0]>0 else(Q(a[1].copy_negate(),a[1].copy_negate()),T(a[0].copy_negate(),a[0].copy_negate()))
	def i(a,b):assert b[0]>0 or b[1]<0;return I(AR(A,B)for A in a for B in b),E(BL(A,B)for A in a for B in b)
	def AS(a):
		A,B=j.sqrt(a[0]),h.sqrt(a[1])
		while T(A,A)>a[0]:A=j.next_minus(A)
		while Q(B,B)<a[1]:B=h.next_plus(B)
		return A,B
	AE=D('1e-40');C0,C1=Y(D(1),AE),c(D(1),AE);BM=lambda a:(Y(j.ln(a[0]),AE),c(h.ln(a[1]),AE));BN=lambda a:(Q(j.exp(a[0]),C0),T(h.exp(a[1]),C1));BO=lambda a,b:(R(a[0],b[0]),R(a[1],b[1]));As=lambda a,b:(Z(L(a[0],b[0]),L(a[1],b[1])),R(L(a[0],b[1]),L(a[1],b[0])));BP=[D(A)for A in H_COEFFS];BQ=[D(A*H_COEFFS[A])for A in C(1,7)];l=D('1e-40');u=[];At=J
	for S in C(3):
		e,f=D(str(A5[z][S][1][0])),D(str(A5[z][S][1][1]))
		for _ in C(7):
			AF,m=BP[6],D(0);v,w=BQ[5],D(0)
			for F in C(5,-1,-1):AF,m=k(Y(Q(AF,e),Q(m,f)),BP[F]),k(Q(AF,f),Q(m,e))
			for F in C(4,-1,-1):v,w=k(Y(Q(v,e),Q(w,f)),BQ[F]),k(Q(v,f),Q(w,e))
			BR=k(Q(v,v),Q(w,w));e=Y(e,AR(k(Q(AF,v),Q(m,w)),BR));f=Y(f,AR(Y(Q(m,v),Q(AF,w)),BR))
		AT=(e,e),(f,f);b=[(A(0),A(0))]*7;b[0]=A(H_COEFFS[6]),A(0)
		for A2 in C(5,-1,-1):
			for F in C(6,0,-1):b[F]=BO(As(b[F],AT),b[F-1])
			b[0]=BO(As(b[0],AT),(A(H_COEFFS[A2]),A(0)))
		Au=AS(R(d(b[0][0]),d(b[0][1])))[1];Av=T(l,l)
		for F in C(2,7):Au=c(Au,T(AS(R(d(b[F][0]),d(b[F][1])))[1],Av));Av=T(Av,l)
		if not Au<Q(AS(R(d(b[1][0]),d(b[1][1])))[0],l):At=K
		u.append(((Y(e,l),c(e,l)),(Y(f,l),c(f,l))))
	C2=a(A[1][0]>D('0.05')for A in u)and a(E(Y(u[A][0][0],u[B][0][0]).copy_abs(),Y(u[A][1][0],u[B][1][0]).copy_abs())>D('0.05')for A in C(3)for B in C(A+1,3));x=[]
	for AT in u:
		AU=[(A(1),A(0))]
		for _ in C(5):AU.append(As(AU[-1],AT))
		n=[]
		for F in C(6):
			y,A0=A(0),A(0)
			for A2 in C(6):
				if ZK_NUM[F][A2]:AG=A(ZK_NUM[F][A2]);y=R(y,L(AG,AU[A2][0]));A0=R(A0,L(AG,AU[A2][1]))
			n.append((i(y,A(3)),i(A0,A(3))))
		x.append(n)
	BS=i(A(str(A5[A9][0][0])),A(3));AW=[]
	for o in C(6):
		n=[]
		for S in C(6):
			Aw=A(0)
			for F in C(3):Aw=R(Aw,R(L(x[F][o][0],x[F][S][0]),L(x[F][o][1],x[F][S][1])))
			n.append(L(BS,Aw))
		AW.append(n)
	BT=A('0.88');AX=[[A(1 if B==C else 0)for C in C(6)]for B in C(6)];Ax=[A(0)]*6;BU=J
	for P in C(6):
		g=Z(AW[P][P],BT)
		for F in C(P):g=Z(g,L(d(AX[P][F]),Ax[F]))
		if g[0]<=0:BU=K;break
		Ax[P]=g
		for s in C(P+1,6):
			Ay=AW[s][P]
			for F in C(P):Ay=Z(Ay,L(L(AX[s][F],AX[P][F]),Ax[F]))
			AX[s][P]=i(Ay,g)
	Az=A(0)
	for o in C(6):
		for S in C(6):Az=R(Az,d(Z(i(A(A6[o][S]),A(A7)),AW[o][S])))
	AY=i(AS(Az),BT)[1];AH=A('1e-4');A3=[]
	for m in C(6):
		n=[]
		for S in C(3):
			y,A0=A(0),A(0)
			for F in C(6):
				if Af[m][F][0]:AG=A(Af[m][F][0]);y=R(y,L(AG,x[S][F][0]));A0=R(A0,L(AG,x[S][F][1]))
			n.append(R(d(y),d(A0)))
		A3.append(n)
	def BV(m):return R(Z(L(m[0][0],Z(L(m[1][1],m[2][2]),L(m[1][2],m[2][1]))),L(m[0][1],Z(L(m[1][0],m[2][2]),L(m[1][2],m[2][0])))),L(m[0][2],Z(L(m[1][0],m[2][1]),L(m[1][1],m[2][0]))))
	AZ=[]
	for o in C(6):
		for S in C(o+1,6):
			BW=[[Z(A3[o][B],A(1))for B in C(3)],[Z(A3[S][B],A(1))for B in C(3)],[A(1)]*3];A_=BV(BW)
			if A_[0]<=D('1e-20')and A_[1]>=D('-1e-20'):continue
			X=[]
			for B0 in C(3):Aa=[A[:]for A in BW];Aa[0][B0]=Aa[1][B0]=AH[1].copy_negate(),AH[0].copy_negate();Aa[2][B0]=A(1);X.append(i(BV(Aa),A_))
			if a(A[0]>0 for A in X):
				BX=J
				for C3 in C(6):
					B1=A(0)
					for F in C(3):B1=R(B1,L(X[F],Z(A3[C3][F],A(1))))
					if B1[1]<Y(AH[0].copy_negate(),D('1e-20')):BX=K;break
				if BX:AZ.append(X)
	B2=I(I(A[0]for A in A)for A in AZ);B3=BL(c(D(1),AH[1]),B2);C4=c(h.ln(B3),AE);Ab=[BM(A)for A in A3[0]];A4=[BM(A)for A in A3[2]];BY=Z(L(Ab[0],A4[1]),L(Ab[1],A4[0]));C5=E(A.copy_abs()for A in i(A4[1],BY));C6=E(A.copy_abs()for A in i(A4[0],BY));AI=V(ceil(M(T(T(c(C5,C6),D(2)),C4))))+2;C7={(0,0),(1,0),(-1,0),(0,1),(0,-1),(1,1),(-1,-1)};B4=0;Ac=D('1e9')
	for BZ in C(-AI,AI+1):
		for Ba in C(-AI,AI+1):
			if(BZ,Ba)in C7:continue
			Bb=[BN(R(L(A(BZ),Ab[B]),L(A(Ba),A4[B])))for B in C(3)]
			if E(A[0]for A in Bb)>=B3:continue
			B4+=1
			for X in AZ:
				Ad=A(0)
				for S in C(3):Ad=R(Ad,L(X[S],Z(Bb[S],A(1))))
				if Ad[0]<Ac:Ac=Ad[0]
	B5=D(0)
	for Bc in(D('-0.5'),D('0.5')):
		for Bd in(D('-0.5'),D('0.5')):
			Ae=A(0)
			for S in C(3):Ae=R(Ae,BN(R(L((Bc,Bc),Ab[S]),L((Bd,Bd),A4[S]))))
			if Ae[1]>B5:B5=Ae[1]
	Be=T(T(BS[1],B5),D('1.01'));B6=At and C2 and BU and B(AZ)==6 and AY<D('3.0e-5')and Q(AR(Y(D(1),AY),c(D(1),AY)),k(D(1),AH[0]))>D('1.00004')and B2>D('0.09')and B4==3 and Ac>D('0.40');Bf=V(T(Be,D(A7)).to_integral_value(rounding=BK))
	def C8(vec):
		I=[H(vec[A]*ZK_NUM[A][B]for A in C(6))for B in C(6)];B,A=[],I[:]
		for J in C(6):
			B.append(A)
			if J<5:
				D=[0]+A[:5];E=A[5]
				if E:
					for F in C(6):D[F]-=E*H_COEFFS[F]
				A=D
		G=U(AJ([[B[C][A]for C in C(6)]for A in C(6)]));assert G%729==0;return G//729
	Bg=[A for A in AB if BA(A6,A)<=Bf];B7=[A for A in Bg if C8(A)==1];Bh=Ar and Bf<Ai and set(B7)=={(1,0,0,0,0,0),(-1,0,0,0,0,0)};return W(ok=Am==B(AC)and An==0 and Ao==0 and B(AC)==382 and BE<1e-05 and Ar and B6 and Bh,zero_float_geom=J,sigma_inv_exact=J,max_order_dedekind_ok=Ar,disc_Oh=BG,exact_frac_enum_ok=J,certified_interval_ok=B6,rouche_roots_ok=At,G_sym_scale=A7,G_sym_rel_err=M(f"{BE:.2e}"),unit_index1_proved=Bh,unit_box_R2_hi=N(M(Be),4),unit_box_pts=B(Bg),unit_box_units=B(B7),roots_of_unity_exact=B(B7),global_hexagon_proof_ok=B6,eps_G_hi=N(M(AY),8),eps_inf=.0001,V_min_lo=N(M(B2),6),B_max_hi=N(M(B3),4),M_box_bound=AI,inner_nonfacet_units=B4,min_nonfacet_gap_lo=N(M(Ac),6),R2=R2,T_lim_int=Ai,nonzero_pts=B(AB),total_orbits=B(AC),exact1=Am,missed_orbits=An,duplicate_orbits=Ao)
def Q(log2x):C=log2x;B=C*L;return C-log2(B)+log2(A+A/B+2./(B*B))
def log2_U_z6(lf,lg):A=2.**Q(lf)/6.;B=2.**Q(lg)/6.;C=(2.**(.5*lf)/(.5*lf*L)+2.**(.5*lg)/(.5*lg*L))/6.;return log2(A+B+C)
NTT3_PRIMES=161*(1<<53)+1,143*(1<<53)+1,140*(1<<53)+1;NTT2_52_PRIMES=1352820*(1<<40)+1,1352670*(1<<40)+1
def AB(m,t=A,d=A):
	if m<=1:return 91.*d
	if m>1<<56:return d*ntt3_F(m)if d>1 else 3.*ntt3_F(ceil(m/2.))+2e1*m
	A=E(2,ceil(log2(m)));F=M(1<<A);K=44.2 if A>55 else 39.7 if A>53 else 26.87 if A>=5 else 29.85 if A>=3 else 30.5;B=t*K*F*A+d*((15e1 if A>53 else 91.)*F+(u*F if F>r else D))
	if A>=3 and A-2<=54 and 3*(1<<A-2)>=m:G=3.*M(1<<A-2);C=A-2;L=39.7 if C>51 else 26.87 if C>=5 else 29.85 if C>=3 else 30.5;B=I(B,t*L*G*C+d*((25e1 if C>51 else 181.)*G+(u*G if G>r else D)))
	if A>=4 and A-3<=51 and 5*(1<<A-3)>=m:H=5.*M(1<<A-3);J=A-3;N=26.87 if J>=5 else 29.85 if J>=3 else 30.5;B=I(B,t*N*H*J+d*(212.*H+(u*H if H>r else D)))
	return B
def ntt3_F(M_prod):return AB(ceil(E(M_prod,A)))
def B9(M_prod):return ntt3_F(M_prod)
def _kar_sb(n):return 6.*n*n+16.*n+2e1 if n<=16 else I(6.*n*n+16.*n+2e1,3.*_kar_sb((n+1)//2)+28.*n)
AC={}
def AD(M_prod,two=K):
	N=two;F=ceil(E(M_prod,A));R=F,bool(N);S=AC.get(R)
	if S is not None:return S
	T=E(1,ceil(F/2.));H=5./3. if N else A;D=2. if N else A;C=AB(F,H,D)
	if T<=512:C=I(C,D*_kar_sb(T))
	V=NTT2_52_PRIMES[0]*NTT2_52_PRIMES[1]
	for U in(54,52,50,48,46,44):
		G=ceil(F*64./U)
		if G<=1<<40 and G*((1<<U)-1)**2<V:
			B=E(2,ceil(log2(G)));O=16.*D*F;J=M(1<<B);W=26.87 if B>=5 else 29.85 if B>=3 else 30.5;C=I(C,2./3.*H*W*J*B+D*(48.*J+(u*J if J>r else .0))+O)
			if B>=3 and 3*(1<<B-2)>=G:K=3.*M(1<<B-2);P=B-2;X=26.87 if P>=5 else 29.85 if P>=3 else 30.5;C=I(C,2./3.*H*X*K*P+D*(108.*K+(u*K if K>r else .0))+O)
			if B>=4 and 5*(1<<B-3)>=G:L=5.*M(1<<B-3);Q=B-3;Y=26.87 if Q>=5 else 29.85 if Q>=3 else 30.5;C=I(C,2./3.*H*Y*L*Q+D*(129.*L+(u*L if L>r else .0))+O)
	AC[R]=C;return C
def AF(M_prod):return AD(M_prod,K)
def mul2_F(M_prod):return AD(M_prod,J)
KH_SPLIT_CAP=.3;KH_F_CAP=.08;KH_G_CAP=.16;KH_FG_CAP=.2
def AG(lo,hi):return 1.000028*(2.**hi-(2.**lo if lo else 0))/L if lo==0 else 1.000028*2.**hi/L
def pbits(lo,hi,cap=G):A=lo;C=KH_SPLIT_CAP if cap is G else cap;B=.5*hi;F=AG(A,B)if not A or A<B else D;return F+C*AG(E(A,B)if A else B,hi)
AH={}
def AA(pb,leaf=9,L=G,c_leaf=AE):
	F=c_leaf;D=leaf;J=ceil(pb/64.)
	if L is G:M=ceil(log2((J+1)/D));return I(AA(pb,D,A,F)for A in C(E(1,M-3),M+2))
	N=J,D,L,F;A=AH.get(N)
	if A is not G:return A
	K=L+4;B=lambda j:D*2**j;O=H(2**(L-A)*(AF(2*B(A-1))+s*2*B(A-1))for A in C(1,L+1));P=H(2**(L-A)*(mul2_F(B(A)+K)+2.*s*(B(A-1)+K))for A in C(1,L+1));A=(O+P+AO*AF(2*(E(J,B(L))+K)))/2**L+F;AH[N]=A;return A
def AA_chunk(pb,leaf=4,L=51,ks2=16,c_leaf=AE):F=ks2;I=c_leaf;J=leaf;K=ceil(ceil(pb/64.)/F);D=L+4;B=lambda j:J*2**j;M=H(2**(L-A)*(AF(2*B(A-1))+s*2*B(A-1))for A in C(1,L+1));N=H(2**(L-A)*(mul2_F(B(A)+D)+2.*s*(B(A-1)+D))for A in C(1,L+1));G=B(L);O=F*AO*AF(2*(E(K,G)+D))+(F-1)*(A+AO)*AF(2*(G+D));return(M+N+O)/2**L+I
_RF2_CACHE={};_RF2_T={};_RF2_F={}
def ret_f2_dp(u,B1,lf,cap):
	U=cap;G=B1;H=lf
	if G>=H:return A
	V=G,H,U;F=_RF2_F.get(V)
	if F is None:
		J=G,H
		if J not in _RF2_T:
			K=G/H;L=24;M=(A-K)/L;g=[M/(K+A*M)for A in C(L)];O={0:A};P={}
			for W in C(1,7):
				Q={}
				for(R,S)in O.items():
					for X in C(L):Y=R+X+1;Q[Y]=Q.get(Y,D)+S*g[X]/W
				O=Q
				for(R,S)in O.items():Z=N(W*K+R*M,6);P[Z]=P.get(Z,D)+S
			_RF2_T[J]=tuple(P.items())
		h=tuple((A,B)for(A,B)in _RF2_T[J]if A*lf>U);I=rho_tab_1024();i=len(I)-1;F=[]
		for j in C(901):
			a=j*.01;b=rho(a)
			if b<=1e-300:F.append(A);continue
			T=D
			for(k,c)in h:
				d=a-k
				if d<=A:T+=c
				else:
					e=d*1024.;B=int(e)
					if B<i:T+=c*(I[B]+(e-B)*(I[B+1]-I[B]))
			F.append(E(D,A-T/b))
		_RF2_F[V]=F
	if u<=D:return A
	f=u*1e2;B=int(f)
	if B>=900:return F[900]
	return F[B]+(f-B)*(F[B+1]-F[B])
def _det_mat(M):
	G=B(M);F=[A[:]for A in M];H=A
	for D in C(G):
		I=E(C(D,G),key=lambda r:U(F[r][D]))
		if I!=D:F[D],F[I]=F[I],F[D];H=-H
		J=F[D][D];H*=J
		for K in C(D+1,G):
			N=F[K][D]/J
			for L in C(D,G):F[K][L]-=N*F[D][L]
	return H
def EI(lf,lg,exc,nf=403.5,ng=468.2):
	O=log2_U_z6(lf,lg);E=[]
	for(P,B)in((nf,lf),(ng,lg)):
		Q=P/B;R=V(N((B-3e1)*10))
		for S in C(R):I=3e1+S*.1;F=I+.1;J=kappa_rho(Q,F/B);E.append((2.**(O-F)*6.*J,J*log(F/I)))
	def T(e_val):
		def G(h):
			B=D;F=A-h
			for(G,H)in E:
				C=G*e_val
				if C<1e2:B+=H*exp(-C*F)
			return A-exp(-B)
		B=A
		for H in C(100):
			F=G(B)
			if U(F-B)<1e-10:return F
			B=F
		return B
	def K(e_val):
		C=e_val;F=T(C);G=C*(A-F);H=D
		for(I,J)in E:B=I*G;H+=J/I*(A-(A+B)*exp(-B)if B<1e2 else A)
		return F,G-H
	X,L=K(exc);M,G=.001,A
	for Y in C(24):
		H=.5*(M+G)
		if K(H)[1]<=1e1*TEXC_REL:M=H
		else:G=H
	return W(h=X,exc_crit=G,surplus_u=L,stalls=L<=1e1*TEXC_REL)
Am={};_DESC_CACHE={}
def EJ(W_k,Rb,g00):
	K=W_k*sqrt(g00)/Rb;M=N=D;L=120
	for R in C(L):
		B=(R+.5)/L;O=5.*B**4/L;F=sqrt(E(D,A-B*B));N+=O*(32./35.)*F**7;P=D
		for S in C(4):
			G=-F-S/4.*K
			while G<F:
				H=E(-F,G);J=I(F,G+K)
				if J>H:Q=D if H<=D<=J else I(U(H),U(J));P+=(J-H)*E(D,A-B*B-Q*Q)**3
				G+=K
		M+=O*(P/4.)
	return M/N
def compute_ledger(track='bn254-gt-dlp',use_db=J,c_tail_z6=G,cap_scale=A,strict_per_owner=J,swar_probe=G,srt_g_cap=G):
	BD=srt_g_cap;BE=strict_per_owner;AX=use_db;u=c_tail_z6;AC=swar_probe;l=cap_scale;AY=load_data();K=AY[C9];o=AY[AV];EK=AY['filtsim_raw'];R,f,BF=OP['lf'],OP['lg'],OP['exc'];g,P,S,AZ=OP['p_min'],OP['p_cut'],OP['p_lat'],OP['lx2'];assert S==OP['p_mid']and AZ==f;v,GC,BG=OP['slack'],OP['slack_b'],OP['w_sb']
	if u is G:u=OP['c_tail_z6']
	if AC is G:AC=D
	import v32_verify as AD;AE=AD.get_ret2d_exact_w(sys.modules[__name__],pmin=g,B=f,odd=2,bstep=.25)if y else G;CG=G if y else AD.get_ret2d_u8(sys.modules[__name__],pmin=g,B=f,odd=2);CH,BH=(AE['get_rg_bin'],AE['get_sf_bin'])if y else(CG['get_rg'],CG['get_sf_s0']);A1=AD.get_exact_23_classes();GD=A1['classes'];AF=ALPHA_F_RAW+A1['ex_f_bits'];EL=ALPHA_G_RAW+A1['ex_g_bits'];EM=I(A,Dm/(K[A8]/M(K['n_in'])));AG=log2_U_z6(R,f);AH=AG+log2(BF)+OP['margin'];AI=K['frac_reg'];EN=K['frac_reg_trunc'];CI=A/AI;AJ=A/EN;CJ=K['log2_V0']+log2(AI);b=K['n_in'];BI=K[B3];assert H(A[2]for A in BI)==K[A8]and H(A[1]for A in K[C8])==K[B1]and K[A8]+K[B1]==b;p=rho_tab_1024();CK=B(p)-1;Aa=A/R;CL=A/f;EO=Dl/L;BJ=[(B,C,A)for(B,C,A,D)in BI if A];CM={}
	for(EP,EQ,ER)in BJ:CM.setdefault(EQ,[]).append((EP,ER))
	ES=BB(CM.items());CN=A7({A[0]for A in BJ});CO=A7({A[1]for A in BJ});BK,CP,CQ=A1['u_vf'],A1['u_vg'],A1['sparse_fg'];Ab=B(BK);from operator import itemgetter as ET;AK=T.sumprod;CR=[[]for A in C(Ab)]
	for(EU,EV,EW)in CQ:CR[EV].append((EU,EW))
	EX=[(C,BB(A[0]for A in A),ET(*(A[1]for A in A))if B(A)>1 else A[0][1])for(C,A)in q(CR)if A]
	def CS(u,ln):
		if u<=A:return A
		E=u*1024.;B=V(E);I=p[B]+(E-B)*(p[B+1]-p[B])if B<CK else rho(u);D=u-A
		if D<=A:F=A
		else:G=D*1024.;C=V(G);F=p[C]+(G-C)*(p[C+1]-p[C])if C<CK else rho(D)
		H=I-EO*F/ln;return H if H>1e-300 else 1e-300
	CT=R
	def AL(d):
		C=U=V=W=X=D;F=48.*d;O=12.*d;i=.9986*EM;j={A:[(CS((A+F-B+AF)*Aa,A+F-B+AF)if AX else rho((A+F-B+AF)*Aa))*(ret_f2_dp((A+F-B+AF)*Aa,F2_B1,CT,F2_CAP)if F2_STAGE_ON and CT>F2_B1 else A)for B in BK]for A in CN};Y={};Z={}
		for A in CO:
			P=A+O;H=[];J=[]
			for K in CP:
				a=v-K
				if a<1e1:H.append(D);J.append(D);continue
				if y:Q=CH(P,v,K)
				else:k=I(484,E(10,ceil(P-K)));Q=CH(k,a)
				R=P-K+EL;c=(CS(R*CL,R)if AX else rho(R*CL))*Q;H.append(c);J.append(c*Q)
			S=[D]*Ab;T=[D]*Ab
			for(L,M,G)in EX:
				if isinstance(G,int):S[L]=M[0]*H[G];T[L]=M[0]*J[G]
				else:S[L]=AK(M,G(H));T[L]=AK(M,G(J))
			Y[A]=S;Z[A]=T
		for(A,l)in ES:
			m,n=Y[A],Z[A];o=A+O
			for(e,f)in l:g=j[e];B=AK(g,m);p=AK(g,n);q=p/B if B>D else D;B*=i;N=f*B;C+=N;U+=f*(B*B);V+=N*(e+F);W+=N*o;X+=N*q
		h=C/b;return CJ+O+log2(E(h,1e-300)),h,U/b,V/C-CONTENT_BITS,W/C,X/C
	A2,r=(-.67955,-.67954)if AX else(-.7,-.65);AM,A3=AL(A2)[0]-AH,AL(r)[0]-AH
	if AM*A3>D:A2,r=-.75,-.02;AM,A3=AL(A2)[0]-AH,AL(r)[0]-AH
	BL=G
	for _ in C(9):
		Ac=r-A3*(r-A2)/(A3-AM)if A3!=AM else .5*(A2+r);BL=AL(Ac);Ad=BL[0]-AH
		if Ad<D:A2,AM=Ac,Ad
		else:r,A3=Ac,Ad
		if U(Ad)<1e-10:break
	m=Ac;CU,BM,EY,BN,BO,EZ=BL;CV=sqrt(E(EY-BM*BM,D)/b)/E(BM,1e-300)/L;CW=sqrt((A-AI)/(K[C7]*AI))/L;BP=sqrt(CV*CV+CW*CW);CX=CJ+12.*m;AN=2.**CX;s=o[A9];BQ=o['GB'];GE=BQ[0][0];Ea=_det_mat(s);Eb=_det_mat(BQ);Ec=BQ[0][0]/s[0][0];CY=2.**m;A4=K['ra0']*CY;A5=K['rb0_ga']*CY;CZ=A5*sqrt(Ec);Ae=A4*sqrt(QA_MAX);Ed=CZ*sqrt(QB_MAX);Af=A/6.*(pi**3/6.)*Ae**6/sqrt(Ea);Ag=.5*(pi**3/6.)*Ed**6/sqrt(Eb);X=Ag;i=Af;BR=log2(Af);Ca=log2(Ag);BS=s[0][0];Cb=[[s[A][B]-s[A][0]*s[0][B]/BS for B in C(1,6)]for A in C(1,6)];Ee=_det_mat(Cb);BT=2.*Ae/sqrt(BS);AO=A/6.*(8.*pi**2/15.)*Ae**5/sqrt(Ee);j=i/AO;O=B_A_SHELLS;Ef=[D,.455,.855];k=X/O;assert k+A<1<<51;Eg=1<<ceil(log2(k+A));Cc=(BT+2.)*(2.*Eg)+k*4.;Eh=log2(Cc);Ei=log2(Ag*2.);Cd=E((2.**A/B for(D,A,B,C)in w if C=='ll'),default=D);Ce=E((2.**A/B for(D,A,B,C)in w if C==d),default=D);Ej=log2(E(8.*(k+A)+32.*k+8.*Cd,48.*k+8.*(Ce+A))+8.25*X+Cc);Cf=log2(E(8.*(k+A)+32.*k+8.*Cd,48.*k+8.*(Ce+A))+8.25*X);Ah=s[0][0]/3.;Cg=E(U(B4(A,B))for(A,B)in o['EMB_W']);BU=1.00003;Ek=BU*A4*A4/Ah;El=BU*A5*A5/Ah;Em=6.*log2(E(H(D*(B*Ek)**C*((A-B)*El)**(4-C)for(C,D)in q((3.,14.072,19.9,7.349,A)))for B in(A/5e2 for A in C(501))))-24.*log2(3.);En=6.*log2(BU*E(((U_BN254+1)*Cg+2.)*(A4*A4*QA_MAX/Ah),A5*A5*QB_MAX/Ah)/3.);BV=j/BG+A;Eo=0;Ep=ceil(BV*BG/j*1.005*1e3)/1e3;BW=W(cr2=BV*BG/j,sb_row=BV,max_sb=Eo,frac_reg_analytic=.6586);Ch=AA(pbits(0,F2_B1,KH_F_CAP),leaf=7,L=F2_L1,c_leaf=C_SRT_G_LEAF)if F2_STAGE_ON and R>F2_B1 else AA(pbits(0,R,KH_F_CAP),leaf=7,L=51,c_leaf=C_SRT_G_LEAF);Ci=AA(pbits(0,F2_B1,KH_F_CAP),leaf=6,L=F2_L1,c_leaf=C_SRT_G_LEAF)if F2_STAGE_ON and R>F2_B1 else AA(pbits(0,R,KH_F_CAP),leaf=6,L=51,c_leaf=C_SRT_G_LEAF);BX=AA_chunk(pbits(F2_B1,R,KH_F_CAP),leaf=4,L=F2_L2,ks2=F2_KS2,c_leaf=C_SRT_G_LEAF)if F2_STAGE_ON and R>F2_B1 else D;Cj=AA(pbits(0,g,KH_G_CAP if BD is G else BD),leaf=8,L=8 if BD is G else G,c_leaf=C_SRT_G_LEAF);Ck=Ch+64.,D_+E0;Eq=Ci+64.;Cl=K[C8];BY=BZ=Cm=D;Ai=0;Er={B:[I(A,E1*rho((B+48.*m-C+AF)*Aa))for C in BK]for B in CN};Cn={}
	for Aj in CO:
		Co=Aj+12.*m;Cp=[];Ba=[]
		for Bb in CP:
			if y:Cq,Cr=BH(Co,v,Bb)
			else:Es=I(484,E(10,floor(Co-Bb)));Cq,Cr=BH(Es,v-Bb)
			Cp.append(Cq);Ba.append(Cr)
		AP=AQ=D;Ak=[D]*Ab
		for(Bc,Et,Bd)in CQ:AP+=Bc*Cp[Bd];AQ+=Bc*Ba[Bd];Ak[Et]+=Bc*Ba[Bd]
		Cn[Aj]=AP,AQ,Ak
	for(Be,Aj,AR,GF)in BI:
		Ai+=AR
		if not AR:continue
		AP,AQ,Ak=Cn[Aj];Eu=(Eq if F0_67_ON and Be+48.*m+_A<=384. else Ck[0])+(I(A,2.*DESC.BI(E(210,V(floor(Be+48.*m))),F2_B1,F2_CAP,512))*BX if BX>D else D);Ev=AP*(C_NORM_G+Cj)+AQ*(C_NORM_F+Eu)+AK(Er[Be],Ak)*Ck[1];BY+=AR*Ev;BZ+=AR*AP;Cm+=AR*AQ
	Al=0;Bf=Cs=D
	for(Ct,Bg)in Cl:
		Al+=Bg
		if y:Bh=AE['get_sf_nonprim'](Ct+12.*m,v)
		else:Ew=I(484,E(20,V(floor(Ct+12.*m))));Bh,_=BH(Ew,v+A)
		Bf+=Bg*(Bh*C_NORM_G);Cs+=Bg*Bh
	assert Ai==K[A8]and Al==K[B1]and Ai+Al==b;BY+=Bf;BZ+=Cs;Bi=BZ/b;Cu=BY/b+64.*Bi;Ex=Bf/b;Ey=Cm/b;Ez=C_HIT_LO if BE else 1.8;Cv=A0*(2.**Q(P_B1_SPLIT)-2.**Q(g));Cw=A0*(2.**Q(P)-2.**Q(P_B1_SPLIT));Cx=A0*(2.**Q(S)-2.**Q(P));E_=Cv+Cw+Cx;Bj=[QA_MAX,I(QA_MAX,A-Ef[1]+SC_GUARD_DELTA)];GG=H(i*(Bj[A]/QA_MAX)**3 for A in C(O));Cy=H(AO*(Bj[A]/QA_MAX)**2.5 for A in C(O));Cz=AJ*S_B1A_SEC;F0=AJ*S_B1B_SEC;F1=AJ;C_=AJ*S_SC_SEC;F2=AJ*Dq;F3=C_B1_ROW+2.+C_B1_ROW_RUN*RUNS_B1A_SEC;F4=C_B1_ROW+2.+C_B1_ROW_RUN*RUNS_B1B_SEC;F5=C_SB_ENTER_X4+C_B1_ROW_RUN*E(D,Dr-A);F6=AD.b1_delta_save_per_cell(sys.modules[__name__],Cz,g)if BE else D;D0=(_WKF*B1_PREF_COV*(Cz*log(P_B1_SPLIT/g)+F0*log(P/P_B1_SPLIT))+F1*log(S/P))*(Ez*1.004+.06)+(Cv*i*F3+Cw*i*F4+Cx*i*C_B1C_ROW+E_*Cy*28.)/AN-F6;F7=D;assert not w or w[0][0]==P and w[-1][1]==S;Bk=Bl=D1=Bm=Bn=D2=An=D
	for(Ao,Ap,n,Aq)in w:
		AS=A0*(2.**Q(Ap)-2.**Q(Ao));F8=EJ(n,Ae,BS)*F2
		for F9 in C(O):D3=sqrt(Bj[F9]/QA_MAX);FA=j*D3;FB=AO*D3**5;D4=FA/M(n)+A;Bm+=AS*FB*(D4*F5 if Aq==d else D4*Dn+Do)/AN
		FC=I(j,2.*n);FD=E(D,j-2.*n);FE=1.005*n;FF=C_B2_INT_X4 if Aq==d else DA+B6;D5=I(A,2.*n/BT);Ar=A-(A-D5*D5)**2.5;FG=(A-Ar)*C_B2_BND1_HIT+Ar*C_B2_BND_HIT+B6;FH=(A-Ar)*C_B2_BND1_MISS+Ar*C_B2_BND_MISS+B6;FI=(FD*FF+FC*FG+FE*FH)/j;Bn+=F8*log(Ap/Ao)*FI;Bk+=AS;Bl+=AS;D6=A0*.5*(2.**(2.*Ap)/(2.*Ap*L-A)-2.**(2.*Ao)/(2.*Ao*L-A));FJ=C_LIST_B2 if Aq==d else Ds;FK=Du if Aq==d else Dv;D2+=.5*AS*X*FJ+O*B5*FK*(D6/n);An+=B2_PREFIX_MULT*2.*(8.*(X+O*B5)*(.5*AS)+O*B5*8.*(D6/n))
	FL=Bl;D7=log(AZ/S);D8=(C_LAT_LEAF+PT_FB_EXC if PT_ON else B7+C_LAT_APPLY)+(AC if AC else D);D9=D7*D8*CI+DF;Bo=2.*KH_G_CAP*(2.**Q(I(AZ,PT_SPLIT))-2.**Q(S));Bp=2.*KH_G_CAP*E(D,2.**Q(AZ)-2.**Q(PT_SPLIT));DC=Bo+Bp;DD=(DC*(C_LAT_LLL+C_LAT_EXC+(PT_CERT_IR if PT_ON else D))+(Bo*PT_BUILD_IR+Bp*PT_BUILD_IR_B if PT_ON else D))/AN;DE=1.05*C_*(C_SCAN_G8+(DB-1)*(C_SCAN_ZERO-C_SCAN_G8)/j)+1024.*Bi*1.05*C_;DG=D0+D1+Bm+Bn+D9+DD+DE+Cu;FM=log2(AN*DG*OP['work_allow']/h);DH=A0*.5*(2.**Q(P)-2.**Q(g));DI=A0*.5*(2.**Q(S)-2.**Q(P));Bq=A0*.5*2.**(2.*P_B1_SPLIT)/(2.*P_B1_SPLIT*L-A);Br=A0*.5*(2.**(2.*P)/(2.*P*L-A)-2.**(2.*P_B1_SPLIT)/(2.*P_B1_SPLIT*L-A));Bs=A0*.5*(2.**(2.*S)/(2.*S*L-A)-2.**(2.*P)/(2.*P*L-A));FN=(DH+A)*(C_LIST_B1*X*x)+(DI+A)*(C_LIST_B1*X)+Dt*((Bq*O*N_SEC_B1A*K_RAD_B1A+Br*O*N_SEC_B1B*K_RAD_B1B)*CC+Bs*O);As=8.*X*DH*x+8.*(Bq*O*N_SEC_B1A*K_RAD_B1A+Br*O*N_SEC_B1B*K_RAD_B1B)*CC;At=8.*X*DI+16.*Bs*O;FO=C_LIST_B1;FP=M(79151674016786875);FQ=M(0x182dba2118d3140c);DJ=Af*(A+SC_GUARD_DELTA)**3;Bt=Ag*(A+SC_GUARD_DELTA)**3;import stor_bound as AT;c=AT.main();assert c['ok'];t=M(AT.Y);DK=M(AT.N_B);Bu=M(AT.N_SC);FR=DJ*(1e3+12.*log2(DJ))+Bt*(1e3+12.*log2(Bt))+2.*FP+3.*FQ+16.*M(1<<37)+16.*M(1<<27)+5e1*(6.*Bt+8.*i)+2e1*X+1.035*(t+DK)*X+128.*i+t*(4.4*i+8.4*Cy)+128.*t*Bu;FS=log2((FN+D2+FR)/h);FT=2.**c['score_rows_total_log2'];FU=2.**c[C6];DL=V(ceil(FU/Dx));assert DL<1<<26;FV=c[C6];GH=2.**c[C5];FW=c[C5];DM=18.*X+256.*2.**S;DN=2.**c['SB1_log2'];assert 7.*DN<=.5*i;DO=log2(B8+E(2.**Cf,M(1<<57))+1072.*DN);assert DM<M(1<<57);DP=64.*X+65536.*2.**P+8.*2.**S;DQ=448.*(Bq*8.*N_SEC_B1A+Br*8.*N_SEC_B1B)+56.*Bs*O if E5 else D;DR=A7({g,P_B1_SPLIT,P,S}|{(A-.5)/.325 for A in C(6,22)if g<(A-.5)/.325<S});DT=H(E(1,ceil((8.*X*A0*.5*(2.**Q(B)-2.**Q(C))*(8. if B<=P else A)+8.*(A0*.5*(2.**(2.*B)/(2.*B*L-A)-2.**(2.*C)/(2.*C*L-A)))*O*(N_SEC_B1A*K_RAD_B1A*8. if B<=P_B1_SPLIT else N_SEC_B1B*K_RAD_B1B*8. if B<=P else 2.)+56.*(A0*.5*(2.**(2.*B)/(2.*B*L-A)-2.**(2.*C)/(2.*C*L-A)))*(64.*N_SEC_B1A if B<=P_B1_SPLIT else 64.*N_SEC_B1B if B<=P else O))/B8))for(C,B)in zip(DR[:-1],DR[1:]));assert DT<=AT.Y;assert(As*8/x+At+An+DQ)/t+DP<B8;assert DO<=c['list_node_log2'];GI=6;DU=c['machine_total_log2'];FX=DU;FY=c;FZ=H(51e1*E(U(B4(o[z][B][A][0],o[z][B][A][1]))for B in C(3))for A in C(6));Fa=H((1022. if A==1 else 51e1)*E(U(B4(o[z][B][A][0],o[z][B][A][1]))for B in C(3))for A in C(6));Fb=6.*log2(U_BN254*Cg*FZ**2+Fa**2);Fc=V(floor(Fb/S));DV=sqrt(E(H((.5 if A>>B&1 else-.5)*Cb[B][D]*(.5 if A>>D&1 else-.5)for B in C(5)for D in C(5))for A in C(32)));Fd=2.*AO*(1.0015+DV/CZ)**5
	def Fe(x):
		if B(x)>=12:C,D,E,F,G,H=x[6],x[7],x[8],x[9],x[10],x[11];assert U(C+(D+E+F+G)/H-A)<.0005;I,J=(C_M4_TG,C_SCALE_TG)if TG_CSR_ON else(4.*C_UNIT_5,C_GEN_1);return C*C_UNIT_5+(D*2.*C_UNIT_5+E*3.*C_UNIT_5+F*I+G*J)/H
		if B(x)==8:return x[7]
		return x[6]*C_UNIT_5+(A-x[6])*(C_SCALE_TG if TG_CSR_ON else C_GEN_1)
	def Ff(key):
		F=EK[key];A=B(F)
		def C(idx):B=[A[idx]for A in F];C=H(B)/A;G=H((A-C)**2 for A in B)/(A-1)if A>1 else D;return C,sqrt(G/A),E(B)
		K,L,M=C(1);N,O,P=C(2);Q,G,Y=C(3);R,G,S=C(4);T,G,G=C(5);U,G,G=C(6);J=[Fe(A)for A in F];V=H(J)/A;X=I(A[14]for A in F)if B(F[0])>=15 else 0;return W(n=A,N_sw_U=K,N_sw_se=L,N_sw_max=M,N_l_U=N,N_l_se=O,N_l_max=P,k5_ev=Q,k5_exp=V,k5_exp_max=E(J),tab_r=R,tab_r_max=S,unit_frac=T,exp_unit=U,min_ncols=X)
	Fg='m184_z6_64.00_64.00_e0.00880_W13_';AU=[Ff(f"{Fg}{A}")for A in C(25,34)];assert a(A['n']>=4 for A in AU);Fh,Fi,Fj,Fk,Fl,Fm,AE,Fn,Au=AU;Av=NC27*l if LLA_ON else NU_SW_CAP*l;DW=Av if LLA_ON else NU_L_CAP*l;Aw=K5_CAP*(K5_LLA if LLA_ON else A);Ax=TAB_R_CAP;Bv=NU_L_CAP/NU_SW_CAP;DX=AG+log2(Av);Ay=AG+log2(DW);Az=5;A_=(NU_SW_CAP*l/Av*(2.*W_ROW*Aw*Ax+u+(Dp if LA_MONT4_ON else 286.))+2.*u)/Bv if LLA_ON else(W_ROW*Aw*Ax+u)/Bv
	def DY(lN,m,n):return(A+CE)*(2.**lN+(0 if LLA_ON else Az))*(A/m+A/n)+6.
	def Fo(lN_cap,m,n):A=DY(lN_cap,m,n);B=m+n;return log2(4.*B**3*ceil(log2(A))*(B9(18.*A)+64e1*A)/h)
	Y=G
	for e in(256,384,512,640,768,1024):
		for Z in(24,32,40,48):
			AW=2.**Ay;DZ=DY(Ay,e,Z);Bw=AW*(A/e+A/Z);Fp=DZ/Bw;Fq=E(Bw,(A+CE)*(AW+(0 if LLA_ON else Az))/Z+4.)/Bw;Fr=(A_+DS)*(Z/e+A)*Fp+(A/e+A/Z)*(A_+(Az*EC+(Z-Az)*ED)+CD)*Fq;Fs=(e+Z)*CD;Da=log2((AW*AW*Fr+AW*Fs+EE+EF+EG+EH+2.**20)/h);Db=Fo(Ay,e,Z);Dc=log2(2.**Da+2.**Db)
			if Y is G or Dc<Y['both']:B0=2.**DX;Bx=ceil(Z/8.);Dd=NU_SW_CAP*l*2.**AG;De=B0*(256.*Bx+256.*Bx)+(2.*Dd*W_ROW*8.+Dd*(8.+Z*32.)if LLA_ON else B0*W_ROW*8.)+2.**55.04*Bx+65.*2.**53;Df=(3.*(e+Z)*e+e*Z)*DZ*32.;Ft=log2(De+Df);Y=W(la=Da,gen=Db,both=Dc,m=e,n=Z,mem_1own=Ft,spmv_mem_log2=log2(De),pm_basis_mem_log2=log2(Df),log2_N_cap=Ay,log2_Ns_cap=DX,c_prod=A_)
	By=R,f,BF
	if By not in Am:Am[By]=EI(R,f,BF,nf=BN,ng=BO)
	Bz=Am[By];Dg=CU-2.25*BP;B_=N(Dg,3),N(Bz['h'],4),R,DESC.CT_CUT,DESC.BOUND_CELL_Q2_ON,DESC.G_HI_ONE_ON,DESC.BOT_R,DESC.SIEVE_HIT,DESC.BOOT_SG_ON,DESC.BOOT_SG_GATES,DESC.BOT_SUBBINS_ON,DESC.DESC_B1_6D6D_ON
	if B_ not in _DESC_CACHE:BH=CH=AL=G;AD.AB.clear();import gc as _gc;_gc.collect();_DESC_CACHE[B_]=DESC.evaluate_descent(AY[CA],rho,B9,AA,pbits,log2_rels=Dg,peel_h=Bz['h'],nf_main=BN,ng_main=BO)
	B2=_DESC_CACHE[B_];A6=CU+2.25*BP;AB=log2(h);BA=E(R,f);Fu=(log2(2.**A6*6e3+2.**BR*2e2+2.**Ca*2e2)if CANON_EXACT_ON else BR+42.8)-AB;C1=R_BN254.bit_length();Fv=1695744+2**17+147456+184320+49152;Fw=92160+2**15+36864+46080+12288;Dh=DESC.Bv((R_BN254*R_BN254).bit_length())[0];Fx=24*(2*(R_BN254*R_BN254).bit_length())*(6.*Dh+4e2)+12*(2*C1)*Dh+1e6;Fy=A6+log2(Fx if SM_CRT_ON else 48*C1*Fv+12*C1*Fw)-AB;Fz=log2(2.**53+2.**54+2.7e10+(PT_GLOBAL_IR if PT_ON else D)+64.*Bu+2.**(A6+30.4)+2.**(A6+14.)+(2.**57 if LLA_ON else D)+8.*Bu*5e1+D7*CI*AN/2041.*28.+DK*(257552.+8192.*Cj)+(1<<F2_L1)*(Ch+(Ci if F0_67_ON else D))+(1<<F2_L2)*BX)-AB;F_=log2(1.25506*2.**BA/(BA*L));G0=F_+23.4-AB;G1=AD.split_ntt3_parts(sys.modules[__name__],2.**A6,R,f);Di=log2(G1['total_ir'])-AB+A;G2=ceil(BA-6.+.53);G3=H(2.**(BA-6.+.53-A-1)*(B9(2.**(A+1))+3.*2.**(A+1))for A in C(G2));G4=log2(2.*G3)-AB;G5=A6+log2(4e2/h);C2=W(collection=FM,chi_setup=65.712288,la=Y['la'],gen=Y['gen'],lists=FS,two_logs=B2['two_log'],canon=Fu,sm=Fy,misc=Fz,fb=G0,split=Di,gtree=G4,log_reconstruct=G5,cert=50.000001,verify=11.000001,wrapper=53.712288)
	if track=='bn254-pairing-inversion':C2['output']=log2(G2_OUTPUT_BOUND/h)
	C3=log2(H(2.**A for A in C2.values()));B0=ceil(2.**Y[C4]);G6=2.**C3/2.**EA;Dj=W(main_matrix=(5. if LLA_ON else 4.)*B0/2.**64,filt_cap_h3_given_H3=E7,split_abort=2.**Di/(2.**E2-2.**E3/h),descent_wald_retry=D,descent_node_abort=D,descent_repeat_ideal=B2.get('p_repeat_loss',D),unified_run_meter=G6,storage_cap_abort=Dz,miller_rabin_64r=2.**69*2.**-128.,group_order_boot_and_sm=(8.+2.*B2['e_trials_per_log'])/R_BN254,numerical_pure_int=D);Dk=A-H(Dj.values());E6=f"{I(floor(Dk*1e6)/1e6,E4):.6f}";CF=F(E6);BC=V(-(-(F(39,100)*2**64)//CF));G7=F(BC,2**64)*CF>=F(39,100);G8=F(BC-1,2**64)*CF<F(39,100);E8=ceil(C3*1e9)/1e9;E9=log2(A+M(F(BC,2**64))*2.**E8);EB=ceil(E9*1e9);G9=f"{EB/1e9:.9f}";GA=a(AU[B][A]>AU[B+1][A]for A in('N_sw_U','N_l_U')for B in C(8));GB=Au['N_sw_max']<NU_SW_CAP*l and Au['N_l_max']<NU_L_CAP*l and Au['k5_exp_max']<Aw and E(A['tab_r_max']for A in AU)<Ax;return W(track=track,use_db=AX,c_tail_z6=u,cap_scale=l,strict_per_owner=BE,swar_probe=AC,op=OP,pt=W(on=PT_ON,pt_fb_exc=PT_FB_EXC if PT_ON else D,pt_global_ir=PT_GLOBAL_IR if PT_ON else D,c_lat_use=D8,c_lat_emit=C_LAT_EMIT if PT_ON else B7,c_lat_apply=C_LAT_APPLY,c_lat_leaf=C_LAT_LEAF if PT_ON else B7+C_LAT_APPLY,cert_ir=PT_CERT_IR if PT_ON else D,build_ir=PT_BUILD_IR if PT_ON else D,build_ir_b=PT_BUILD_IR_B if PT_ON else D,pt_split=PT_SPLIT,build_ir_log2=log2(PT_BUILD_IR),build_ir_b_log2=log2(PT_BUILD_IR_B),n_orb_lat=DC,n_orb_lat_a=Bo,n_orb_lat_b=Bp,lat_lll_c_per_orbit=C_LAT_LLL+C_LAT_EXC+(PT_CERT_IR+PT_BUILD_IR if PT_ON else D),lat_lll_c_per_orbit_b=C_LAT_LLL+C_LAT_EXC+(PT_CERT_IR+PT_BUILD_IR_B if PT_ON else D)),pool=W(n_total=K[C7],n_in=b,n_prim_in=K[A8],frac_reg=AI,frac_reg_analytic=BW['frac_reg_analytic']),geometry=W(log2_U=AG,log2_V=CX,se_bits=BP,log2_Vb=Ca,log2_Na=BR,log2_Na_shell=log2(Af/O),log2_N5=log2(AO),L_b_avg=j,L_max=BT,Ra=N(A4,2),Rb_GA=N(A5,2),sb_row=BW['sb_row'],max_sb=BW['max_sb'],cr2_tight=Ep,p_occ_b2=Bl/E(Bk,A),p_ent_b2=FL/E(Bk,A),nf_rel=BN,ng_rel=BO,r_g=EZ,sf=Bi,s0=Ey,score_arena_log2=Eh,vb_score_log2=Ei,b0_blocks=O,n_sc_nodes_exp=Dw,sc_block_exp=CB,sc_w_subband=Dy,sc_guard_delta=SC_GUARD_DELTA,stor_bound=FY,live_score_total_log2=N(log2(FT),4),cs_blocks_max=DL,lat_8b_direct_ptr=J,delta5_blichfeldt=N(DV,6),n5_disc_ub_log2=N(log2(Fd),4),list_1node_ram_log2=DO,b1_lists_log2=N(log2((As+At)/t),4),lists_8x_log2=N(log2((As*8/x+At+An)/t),4),lists_node_max_log2=N(log2((As*8/x+At+An+DQ)/t+DP),4),b1_band_shards_total=DT,b1_build_scratch_log2=N(log2(DM),4),emit_1own_ram_log2=FW,score_1node_ram_log2=FV,det_max_pf_lat=Fc,b2_1p_ram_log2=Ej,b2_build_1p_ram_log2=Cf,avg_b2_list_ir=N(FO,3),ram_log2=DU,peak_global_ram_cap_log2=FX,sup_nf_bits=N(Em,2),sup_ng_bits=N(En,2)),per_cell=W(total=DG,rep_b0=F7,rep_lo=D0,probe=D1,occ_sb=Bm,hi_ap=Bn,lat_b2=D9,lat_lll=DD,scan_zero=DE,cof=Cu,cof_nonprim=N(Ex,6),n_prim_exact=Ai,n_nonprim_exact=Al,nonprim_bins_n=B(Cl)),la=W(bw=[Y['m'],Y['n']],log2_N_cap=Y['log2_N_cap'],log2_Ns_cap=Y[C4],W_row=W_ROW,nu_sw_cap=Av,nu_l_cap=DW,k5_cap=Aw,tab_r_cap=Ax,pf_rl_cap=Bv,c_prod=A_,spmv_mem_log2=N(Y['spmv_mem_log2'],4),pm_basis_mem_log2=N(Y['pm_basis_mem_log2'],4),mem_1own_log2=Y[C0],fits_1own=Y[C0]<64.,h3_mode='fixed_instance_deterministic_4cap',ladder_all4_monotonic=GA,all_runs_28_below_4caps=GB,filtsim_cur20=Fh,filtsim_cur21=Fi,filtsim_cur22=Fj,filtsim_cur23=Fk,filtsim_cur24=Fl,filtsim_cur25=Fm,filtsim_cur26=AE,filtsim_cur27=Fn,filtsim_cur28=Au,peel=Bz),descent=B2,rows=C2,trim_ir_log2=57. if LLA_ON else .0,exp_run=C3,exp_run_decl=f"{E8:.9f}",fail_terms=Dj,succ_exact=Dk,succ_decl=E6,K_gate=BC,gate_passes=G7,gate_prev_fails=G8,claim_exact=E9,claim_decl=G9,score_numerator=str(EB))
_OH_U=(1,-1,-1,-1,1,0),(-1,1,1,1,0,0),(1,1,0,1,-1,0),(0,0,1,0,0,1),(-1,0,0,0,0,1),(1,0,0,-1,0,-1),(0,-1,0,-1,1,0),(1,0,0,0,1,-1),(0,1,1,1,0,1),(-3,0,2,1,0,1),(0,1,0,0,0,0),(1,0,-1,0,0,0),(-1,2,2,1,0,1),(-1,0,0,1,0,2),(-1,-1,-1,0,-1,1);_OHM_CACHE=G;c=G
def AJ(m):
	B=[A[:]for A in m];H=1;D=1
	for A in C(6):
		if B[A][A]==0:
			for E in C(A+1,6):
				if B[E][A]:B[A],B[E]=B[E],B[A];D=-D;break
			else:return 0
		I=B[A][A];J=B[A]
		for K in C(A+1,6):
			F=B[K];L=F[A]
			for G in C(A+1,6):F[G]=(F[G]*I-L*J[G])//H
		H=I
	return D*B[5][5]
def is_ideal_primitive_oh(a,b):
	if T.gcd(*a,*b)>1:return K
	global _OHM_CACHE,c
	if c is G:
		if _OHM_CACHE is G:
			F=[[[1 if B==A else 0 for B in C(6)]for A in C(6)]for A in C(6)];Q=0
			for E in C(1,6):
				F[E][0]=F[0][E]
				for R in C(E,6):F[E][R]=F[R][E]=_OH_U[Q];Q+=1
			_OHM_CACHE=F
		F=_OHM_CACHE;c=[[[F[C][A][B]for C in C(6)]for B in C(6)]for A in C(6)]
	S=c;V=T.sumprod;O=[[V(a,S[A][B])for B in C(6)]for A in C(6)];P=[[V(b,S[A][B])for B in C(6)]for A in C(6)];N=T.gcd(AJ(O),AJ(P))
	if N==1:return J
	A=[[A%N for A in A]for A in O+P]+[[N if B==A else 0 for B in C(6)]for A in C(6)]if N else O+P;Y=B(A);L=0
	for H in C(6):
		while J:
			M=[B for B in C(L,Y)if A[B][H]]
			if not M:return K
			if B(M)==1:
				D=M[0]
				if D!=L:A[L],A[D]=A[D],A[L]
				if U(A[L][H])!=1:return K
				L+=1;break
			D=I(M,key=lambda i:U(A[i][H]))
			if A[D][H]<0:A[D]=[-A for A in A[D]]
			Z=A[D][H];d=A[D]
			for E in M:
				if E==D:continue
				W=A[E];e=W[H]//Z
				for X in C(H,6):W[X]-=e*d[X]
	return J