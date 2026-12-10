A5=enumerate
A4=reversed
A1=round
q=all
t=set
V=sum
U=pow
O=range
A2='ncols'
A3='N_sw'
Ad='two_sided_surv_max_over_up'
b='N_l_U'
Z='N_sw_U'
A8=A3
A9=A2
Ai='descent'
Bd='pool_quad'
Be=bytearray
AF='boot'
AE='special_q'
B1=A4
a='frac_reg'
A7='res_fano_v_over_m'
T='texc'
N='surplus'
AQ='EMB_ZK'
AR='t4_geom'
A6=next
y='mean_M_over_mu'
s='pgf_ok'
r='ok'
AH=list
o=complex
l=sorted
h=float
j=q
g=A5
c=zip
Y=dict
X=U
W=any
S=None
Q=tuple
R=min
P=int
L=True
K=.0
I=abs
J=False
H=A1
G=1.
B=max
D=V
A=len
C=O
import bisect as B3,functools as Ce,heapq as z,json,math as k,random
from fractions import Fraction as F
from math import ceil,exp,floor,log2,pi,sqrt
from pathlib import Path
import model_bn254_v6 as M,descent_bn254_v6 as DESC
E=k.sumprod
def _mv6(Mat,v):A=Mat;return[E(A[0],v),E(A[1],v),E(A[2],v),E(A[3],v),E(A[4],v),E(A[5],v)]
def Cy(A,B):return[[D(A[E][C]*B[C][F]for C in C(6))for F in C(6)]for E in C(6)]
def Bf(G,v):return E(v,(E(G[0],v),E(G[1],v),E(G[2],v),E(G[3],v),E(G[4],v),E(G[5],v)))
def _det_int(Mat):
	E=A(Mat);B=[A[:]for A in Mat];G=J=1
	for D in C(E-1):
		if B[D][D]==0:
			F=A6((A for A in C(D+1,E)if B[A][D]),-1)
			if F<0:return 0
			B[D],B[F]=B[F],B[D];G=-G
		F=B[D][D]
		for H in C(D+1,E):
			for I in C(D+1,E):B[H][I]=(B[H][I]*F-B[H][D]*B[D][I])//J
		J=F
	return G*B[E-1][E-1]
def _eval_poly_mod(cs,s,p):
	A=0
	for B in B1(cs):A=(A*s+B)%p
	return A
def _eval_zk_mod(vec,s,p):
	B=X(3,-1,p);A=[1]
	for E in C(5):A.append(A[-1]*s%p)
	return D(vec[B]*(D(M.ZK_NUM[B][C]*A[C]for C in C(6))%p)for B in C(6)if vec[B])*B%p
def _is_prime(n):return n>=2 and j(n%A for A in C(2,P(n**.5)+1))
def verify_swar_sb_u7_and_stageB():
	Bg=M.load_data();s=Bg[AR];Dv=Bg[Bd]['kap'];Cz,C_,AS,Dw,Bh=s['GA'],s['GB'],s['SMAT'],s['FAC6'],s['UMATS'];Bi=[[o(A,B)for(A,B)in A]for A in s[AQ]];D0=[o(A,B)for(A,B)in s['EMB_W']];Bj=Cy(AS,AS);a=random.Random(20261120);AT=0;D1=0x8000800080008000;Bk=M.rand_below;Bl=a.getrandbits
	for i in C(2000):
		D2=a.random()<G/9.;Bm=48 if D2 else 0;Bn=0;Bo=J
		for Dx in C(16):
			Bp=[3520+Bk(Bl,2401)for A in C(4)];Bq=[Bk(Bl,8481)for A in C(4)];D3=[32768-A+Bm for A in Bp];A5=[D3[A]+Bq[A]for A in C(4)]
			if W(A>=65536 for A in A5):AT+=1
			D4=A5[0]|A5[1]<<16|A5[2]<<32|A5[3]<<48;Bn|=D4
			if W(Bq[A]+Bm>=Bp[A]for A in C(4)):Bo=L
		if(Bn&D1!=0)!=Bo:AT+=1
	AU=K
	for i in C(500):
		Br=[a.randint(-450,450)for A in C(6)];Bs=[a.randint(-750,750)for A in C(6)]
		if not W(Br)or not W(Bs):continue
		Bt=Bu=K
		for A0 in C(3):Bv=D(Bi[A0][A]*Br[A]for A in C(6));Bw=D(Bi[A0][A]*Bs[A]for A in C(6));Ao=M.U_BN254*D0[A0]*(Bv*Bv);Bx=Ao-Bw*Bw;Bt+=log2(Bx.real**2+Bx.imag**2);Bu+=log2(Ao.real**2+Ao.imag**2)
		AU=B(AU,I(Bt-Bu))
	By=M._primes_upto(16383);Ap=By[1:];U=(1<<64)-1
	if M._P17_G_CACHE is S:
		D5=M._primes_upto((1<<17)-1);m=[]
		for E in D5:
			if E>=16384:
				if M.U_BN254%E==0:m.append(E);continue
				if E&7 not in(1,3):continue
				Aq=M._ppow_h([0,1,0,0,0,0],E,E);Aq[1]=(Aq[1]-1)%E;A6=M._pgcd(Aq,M.H_COEFFS,E)
				if A(A6)>1:
					Bz=M._pmod([-A%E for A in M.G_LEAD_COEFFS],A6,E)
					if A(M._pgcd(Bz,A6,E))>1:m.append(E);continue
					p=M._ppowmod(Bz,(E-1)//2,A6,E);p[0]=(p[0]-1)%E
					if A(M._pgcd(p,A6,E))>1:m.append(E)
		M._P17_G_CACHE=m
	m=M._P17_G_CACHE;A7=l(Ap+m,reverse=L);AV,Ar=[],[];D6=(1<<64)-1
	for E in A7:
		B_=J
		for(C0,C1)in g(AV):
			if C1*E<=D6:AV[C0]=C1*E;Ar[C0].append(E);B_=L;break
		if not B_:AV.append(E);Ar.append([E])
	AW=AH(c(AV,Ar));C2=[]
	for(C3,D7)in AW:n=C3<<64-C3.bit_length();As=((1<<128)-1)//n-(1<<64);C2.append((n,As,[X(1<<64,A,n)for A in C(1,8)],[(A,X(A,-1,1<<64),U//A)for A in D7]))
	At=[2]+A7;AX=0;AY=0;D8=k.sumprod
	for i in C(20):
		u=a.getrandbits(390)|1<<389
		for i in C(3):u*=At[a.randrange(A(At))]
		if m:u*=m[a.randrange(A(m))]
		C4=Ap[a.randrange(A(Ap))]
		if u.bit_length()+3*C4.bit_length()<=511:u*=C4**3
		Au=1;C5=(u&-u).bit_length()-1;D9=u>>C5;Au<<=C5;A8=[D9>>64*A&U for A in C(8)];Av=30
		for(n,As,AZ,C6)in C2:
			Av+=66+4*A(C6);Aw=A8[0]+D8(A8[1:],AZ);A9=Aw&U;DA=Aw>>64&U;DB=Aw>>128;Ax=A9+DA*AZ[0]+DB*AZ[1];AA=Ax&U;AB=Ax>>64&U;DC=Ax>>128
			if DC:AA+=AZ[1];AB+=AA>>64;AA&=U
			if AB>=n:AB-=n
			C7=As*AB;Ay=(C7&U)+AA;DD=(C7>>64)+AB+(Ay>>64)+1&U;Ay&=U;y=AA-DD*n&U
			if y>Ay:y=y+n&U
			if y>=n:y=y-n&U
			for(E,C8,DE)in C6:
				if y*C8&U<=DE:
					while L:
						Av+=50;C9=[0]*8;Az=0
						for AC in C(8):CA=A8[AC]-Az;A_=1 if CA<0 else 0;CB=(CA&U)*C8&U;C9[AC]=CB;Az=(CB*E>>64)+A_
						if Az==0:A8=C9;Au*=E
						else:break
		AY=B(AY,Av);DF=D(A8[A]<<64*A for A in C(8));B0=u;CC=1
		for E in At:
			while B0%E==0:B0//=E;CC*=E
		if Au!=CC or DF!=B0:AX+=1
	CD,DG,Bh,AS,Bj,CE=M.build_exact_int_geom(s);B1=Bf
	def DH(a):
		if Q(-A for A in a)<Q(a):return J
		for D in C(6):
			E=B1(DG[D],a)
			if E<0:return J
			if E==0:
				A=_mv6(Bh[D],a);F=[-A for A in A]
				if Q(F if Q(F)<Q(A)else A)<Q(a):return J
		for H in(AS,Bj):
			B=_mv6(H,a);G=[-A for A in B]
			if Q(G if Q(G)<Q(B)else B)<Q(a):return J
		return L
	A1=[]
	for E in C(101,1800,2):
		if not _is_prime(E):continue
		for f in C(E):
			if _eval_poly_mod(M.H_COEFFS,f,E)==0:
				CF=-((M.U_BN254+1)%E*_eval_poly_mod(M.W_COEFFS,f,E)+2)%E
				if CF==0:continue
				CG=X(CF,-1,E)
				if X(CG,(E-1)//2,E)==1:
					for B2 in C(1,(E+1)//2):
						if B2*B2%E==CG:A1.append((E,f,B2));break
		if A(A1)>=24:break
	DI=36*CE;DJ=P(H(11e1/(C_[0][0]/Cz[0][0])*CE));V=[]
	for DK in C(-2,3):
		for DL in C(-2,3):
			for DM in C(-2,3):
				for DN in C(-2,3):
					for DO in C(-2,3):
						for Aa in C(-2,3):
							O=[Aa,DO,DN,DM,DL,DK]
							if W(O)and(B3:=B1(CD,O))<=DI and DH(O):V.append((B3,O))
	V.sort(key=lambda x:x[0]);V=V[:80];v,AD=[],[]
	for DP in C(1,3):
		for DQ in C(-2,3):
			for DR in C(-2,3):
				for DS in C(-2,3):
					for DT in C(-2,3):
						AE=[(A,B4,B3)for A in C(-6,7)if(B3:=B1(CD,(B4:=[A,DT,DS,DR,DQ,DP])))<=DJ]
						if AE:
							v.append((A(AE),[A[1]for A in AE],[A[2]for A in AE]))
							for(i,B4,DU)in AE:AD.append((B4,DU,A(AD)))
						if A(v)>=50:break
					if A(v)>=50:break
				if A(v)>=50:break
			if A(v)>=50:break
		if A(v)>=50:break
	w={(B,D):0 for B in C(A(V))for D in C(A(AD))};Ab=0
	for(E,f,AF)in A1:
		DV=[_eval_zk_mod(A,f,E)for(B,A)in V];DW=[_eval_zk_mod(A,f,E)for(A,B,B)in AD];B5={}
		for(N,DX)in g(DV):B5.setdefault(DX,[]).append(N)
		for(Ac,DY)in g(DW):
			AG=AF*DY%E;DZ=(E-AG)%E
			for N in B5.get(AG,()):w[N,Ac]+=1;Ab+=1
			for N in B5.get(DZ,()):w[N,Ac]+=1;Ab+=1
	Z=4;CH={A:0 for A in w};CI={Q(A):B for(A,C,B)in AD};CJ=[A for(A,B)in V];CK=A(t(CJ))<A(CJ);CL=B6=B7=0;B8=S;B9=L
	for(E,f,AF)in A1:
		BA=X(AF,-1,E);x=(E+Z-1)//Z;b=A(V);Ad=[0]*x;CM=[0]*b;CN=[0]*b
		for(N,(i,O))in g(V):d=_eval_zk_mod(O,f,E)*BA%E;F=d//Z;Ad[F]+=1;CM[N]=F;CN[N]=N<<8|d&Z-1
		Ae=[0]*(x+1);BB=[0]*x;Af=0;Ag=Be((x+15)//8+1);CO=0
		for F in C(x):
			Ae[F]=Af;BB[F]=Af
			if Ad[F]:Ag[F>>3]|=1<<(F&7);CO+=1
			Af+=Ad[F];Ad[F]=0
		if CO>R(x,b):B9=J
		Ae[x]=Af;CP=[0]*b
		if B8 is S:B8=bytes(Ag)
		for N in C(b):F=CM[N];CQ=BB[F];CP[CQ]=CN[N];BB[F]=CQ+1
		for(AI,AJ,i)in v:
			A2=_eval_zk_mod(AJ[0],f,E)
			for BC in(1,-1):
				BD=A2 if BC==1 else-(A2+AI-1)%E;BE=(A2+AI-1)%E if BC==1 else-A2%E;Da=[(BD//Z,BE//Z)]if BD<=BE else[(BD//Z,x-1),(0,BE//Z)]
				for(Ah,Db)in Da:
					AK=Db-Ah+1;CL+=AK;assert AK<=8,f"1-byte occ_bm overflow: n_span={AK} > 8";CR=Ah>>3;Dc=Ah&7;Dd=Ag[CR]|Ag[CR+1]<<8;CS=Dd>>Dc&(1<<AK)-1
					if CS==0:continue
					for A0 in C(AK):
						if CS>>A0&1:
							B6+=1;B7+=1;F=Ah+A0
							for De in C(Ae[F],Ae[F+1]):
								CT=CP[De];d=F*Z|CT&Z-1;N=CT>>8;p=(d-A2)%E if BC==1 else(-d-A2)%E
								if p<AI:CH[N,CI[Q(AJ[p])]]+=1
	CU=D(1 for A in w if CH[A]!=w[A]);BF=BG=BH=0;AL=(1<<64)-1;z=835
	for T in((1<<44)+7,(1<<55)-55):
		for q in(0,1,255,256,T-1,T-z,T-z+5,T-100):
			for AM in(1,-1):
				BI=q if AM==1 else-(q+z-1)%T;A3=(q+z-1)%T if AM==1 else-q%T;Df=AH(C(BI>>8,(A3>>8)+1))if BI<=A3 else AH(C(BI>>8,T+255>>8))+AH(C(0,(A3>>8)+1))
				for BJ in Df:
					AN=BJ<<8;CV=((AN-q if BJ>=q>>8 else T-q+AN)if AM==1 else A3-AN if BJ<=A3>>8 else A3+T-AN)&AL
					for BK in(0,1,7,127,128,254,255):
						BL=AN+BK
						if BL>=T:continue
						BM=(BL-q)%T if AM==1 else(-BL-q)%T;CW=BK+CV&AL if AM==1 else CV-BK&AL
						if(CW<z)!=(BM<z)or BM<z and CW!=BM:BF+=1
		BN=[a.randrange(T)for A in C(6)];Dg=[A&268435455 for A in BN];Dh=[A>>28 for A in BN];Di=(1<<64)%T
		for i in C(32):
			O=[a.randrange(0,8192)for A in C(6)];CX=D(O[A]*Dg[A]for A in C(6));BO=D(O[A]*Dh[A]for A in C(6));CY=BO>>36;Dj=(BO<<28)+CX&AL;Dk=(BO<<28&AL)+CX>>64;CY+=Dk;A_=(Dj+CY*Di)%T
			if A_!=D(O[A]*BN[A]for A in C(6))%T:BH+=1
	CZ=[];Ca={}
	for(N,(Dl,O))in g(V):Ca.setdefault(Q(O[1:]),[]).append((O[0],N,O))
	for Ai in Ca.values():Ai.sort();CZ.append(Ai)
	r,A9,Dm=A1[0];BP=X(Dm,-1,r);Dn=_eval_zk_mod([1,0,0,0,0,0],A9,r)*BP%r;h=(r+Z-1)//Z;b=A(V);Cb=[0]*h;Cc=[0]*b;Cd=[0]*b
	for(N,(Dl,O))in g(V):d=_eval_zk_mod(O,A9,r)*BP%r;F=d//Z;Cb[F]+=1;Cc[N]=F;Cd[N]=N<<8|d&Z-1
	AO=[0]*(h+1);BQ=[0]*h;e=0
	for F in C(h):AO[F]=e;BQ[F]=e;e+=Cb[F]
	AO[h]=e;Ce=[0]*b
	for N in C(b):F=Cc[N];Ce[BQ[F]]=Cd[N];BQ[F]+=1
	Aj=[0]*h;Cf=[0]*b;Cg=[0]*b;BR=0
	for Ai in CZ:
		BS=S;Ak=0
		for(Aa,N,O)in Ai:Ak=(Ak+Dn)%r if BS is not S and Aa==BS+1 else _eval_zk_mod(O,A9,r)*BP%r;BS=Aa;F=Ak//Z;Aj[F]+=1;Cf[BR]=F;Cg[BR]=N<<8|Ak&Z-1;BR+=1
	AP=[0]*(h+1);BT=[0]*h;e=0;Ch=Be((h+15)//8+1)
	for F in C(h):
		AP[F]=e;BT[F]=e
		if Aj[F]:Ch[F>>3]|=1<<(F&7)
		e+=Aj[F];Aj[F]=0
	AP[h]=e;Ci=[0]*b
	for AC in C(b):F=Cf[AC];Ci[BT[F]]=Cg[AC];BT[F]+=1
	BU=bytes(Ch)==B8;BV=AP==AO and j(l(Ci[AP[A]:AP[A+1]])==l(Ce[AO[A]:AO[A+1]])for A in C(h))and BU
	if not BV:BG=1
	Cj={A:0 for A in w}
	for(E,f,AF)in A1:
		BA=X(AF,-1,E);Ck=[0]*E;Cl=[0]*A(V)
		for(N,(i,O))in g(V):d=_eval_zk_mod(O,f,E)*BA%E;Ck[d]+=1;Cl[N]=d
		Al=[0]*(E+1);BW=[0]*E;e=0
		for BX in C(E):Al[BX]=e;BW[BX]=e;e+=Ck[BX]
		Al[E]=e;Cm=[0]*A(V)
		for N in C(A(V)):d=Cl[N];Cm[BW[d]]=N;BW[d]+=1
		for(AI,AJ,i)in v:
			for p in C(AI):
				AG=_eval_zk_mod(AJ[p],f,E);Ac=CI[Q(AJ[p])]
				for Cn in(AG,-AG%E):
					for Do in C(Al[Cn],Al[Cn+1]):Cj[Cm[Do],Ac]+=1
	Co=D(1 for A in w if Cj[A]!=w[A]);BY=0;Am=floor(468/14);An=[(0,Am+1),(883.,960+Am+1),(1767.,1920+Am+1)];Cp=j(An[A][1]<An[A+1][0]for A in C(A(An)-1))
	for Dp in(0,1,2):
		for i in C(50):
			BZ=D(a.uniform(55.25,6e1)for A in C(Dp))
			if BZ>14e1:continue
			Cq=a.uniform(K,B(.5,R(11e1,168.-BZ)));Cr=468.-BZ-Cq;Cs=a.randint(8,R(Am,P(Cr/14.)));Dq=[Cr/Cs]*Cs;Dr=D(floor(16.*A)for A in Dq);Ct=floor(7488.)-Dr-floor(16.*Cq)
			if Ct<=2240:
				if not W(A<=Ct<=B for(A,B)in An):BY+=1
	Ba=0
	for i in C(1000):
		Cu=a.randint(6400,8000);Cv=Cu-2720;Ds=32768-Cv;Cw=a.randint(0,Cv+200);Dt=Cw+48+Ds&32768!=0;Du=Cu-48-Cw<=2720
		if Dt!=Du:Ba+=1
	A4=P(2.**45.352);Bb=[(A,B)for A in(0,400,795)for B in(0,1,(1<<32)-1,1<<32,(1<<32)+1,(1<<44)+12345,A4-1)];Bc=[A*A4+B for(A,B)in Bb];Cx=A(t(Bc))==A(Bb)and j(0<=A<1<<56 for A in Bc)and j((A//A4,A%A4)==(B,C)for(A,(B,C))in c(Bc,Bb))and 0*A4+0!=0*A4+(1<<32);return Y(ok=CU==0 and B9 and BF==0 and BG==0 and BU and BH==0 and BV and Co==0 and CK and AT==0 and AX==0 and Cp and BY==0 and Ba==0 and Cx and AU<=1e-12 and Ab>=1400,zero_float_geom=L,det_occ_bound_ok=B9,flat_array_zero_dict_build=L,flat_sbu7_exact_ok=BU,zero_sort_exact_ok=BV,exact_slot_cutoff_M_t=L,packed_8b_u64_wrap_errors=BF,band2_a0_line_build_errors=BG,split28_6coord_res_errors=BH,band0_block_direct_apply_mismatches=Co,qa_stored_in_record=J,qa_ties_tested=CK,scalar_swar_10k_errors=AT,p2_shift_threshold_errors=Ba,a_slot_64bit_linear_ok=Cx,max_ng_invariance_bits=AU,p14_primes=A(By),p17_g_split_primes=A(m),p17_strip_odd_primes=A(A7),p17_word_chunks=A(AW),p14_zero_gcd_gm_ok=AX==0 and AY<=M.C_SB and A(AW)*66+A(A7)*4+30+1600<=M.C_SB,p14_strip_ops_max=AY,p14_strip_ops_e16=A(AW)*66+A(A7)*4+30+800,p14_strip_errors=AX,stageB_window_disjoint=Cp,stageB_window_false_neg=BY,sb_u7_hits=Ab,sb_u7_mismatches=CU,sb_total=CL,sb_occ=B6,sb_ent=B7,sb_occ_skip_pct=H(1e2*(G-B7/B(1,B6)),2))
def verify_12d_descent_lattices():
	AG=M.load_data();AH=AG[AR];e=M.load_witnesses();AI=[[o(A,B)for(A,B)in A]for A in AH[AQ]];BQ=[o(A,B)for(A,B)in AH['EMB_W']];q={A:[D(B[A]*AI[E][1]**A for A in C(6))for E in C(3)]for(A,B)in M.F_REC_COEFFS.items()};AJ,Br=6.*log2(M.U_BN254),6.*log2(M.P_BN254);Aj=[[1,0,1,-1,-3,-3],[0,1,-1,0,-1,-1],[0,0,-1,1,1,3],[0,0,-1,-1,0,2],[0,0,1,0,1,-1],[0,0,0,1,1,2]];AK=_det_int
	def Z(a,b):
		A=[0]*11
		for D in C(6):
			if a[D]:
				for B in C(6):A[D+B]+=a[D]*b[B]
		for E in C(10,5,-1):
			F=A[E]
			if F:
				A[E]=0
				for B in C(6):A[E-6+B]-=F*M.H_COEFFS[B]
		return A[:6]
	def Ak(poly_num,denom):
		B=denom;D,A=[],poly_num[:]
		for J in C(6):
			D.append(A)
			if J<5:
				E=[0]+A[:5];F=A[5]
				if F:
					for G in C(6):E[G]-=F*M.H_COEFFS[G]
				A=E
		H=I(AK([[D[B][A]for B in C(6)]for A in C(6)]));assert H%B**6==0;return H//B**6
	def BR(a,b):
		G=[D(a[A]*M.ZK_NUM[A][B]for A in C(6))for B in C(6)];H=[D(b[A]*M.ZK_NUM[A][B]for A in C(6))for B in C(6)];A,B=Z(G,G),Z(H,H);L=Z(M.W_COEFFS,A);N=Ak([(M.U_BN254+1)*L[C]+2*A[C]+B[C]for C in C(6)],9);E=[[1,0,0,0,0,0],A];F=[[1,0,0,0,0,0],B]
		for Q in C(3):E.append(Z(E[-1],A));F.append(Z(F[-1],B))
		I=[0]*6
		for(J,O)in M.F_REC_COEFFS.items():
			P=Z(Z(O,E[J//2]),F[4-J//2])
			for K in C(6):I[K]+=P[K]
		return Ak(I,3**8),N
	def Al(vec,mod):A=X(3,-1,mod);return[D(vec[A]*M.ZK_NUM[A][B]for A in C(6))*A%mod for B in C(6)]
	Am=Q(Q(A.real for A in A)for A in AI);An=Q(Q(A.imag for A in A)for A in AI);f=k.sumprod
	def AL(a,b,need_f=L):
		N=O=K;U=B(B(I(A)for A in a),B(I(A)for A in b),1);L=B(0,U.bit_length()-40);P=h(1<<L);Q=[A/P for A in a];R=[A/P for A in b]
		for A in C(3):
			S=o(f(Am[A],Q),f(An[A],Q));T=o(f(Am[A],R),f(An[A],R));D,E=S*S,T*T;F=((M.U_BN254+1)*BQ[A]+2.)*D+E;O+=log2(F.real*F.real+F.imag*F.imag)+4.*L
			if need_f:G,H=D*D,E*E;J=q[8][A]*G*G+q[6][A]*G*D*E+q[4][A]*G*H+q[2][A]*D*H*E+q[0][A]*H*H;N+=log2(J.real*J.real+J.imag*J.imag)+16.*L
		return N,O
	BS=log2(AG[Ai]['cells']['4']);g=[k.factorial(A)for A in C(13)];AM=[]
	for r in C(2):
		for s in C(2):
			for t in C(5):
				Ao=16-16*r-9*s-4*t
				if Ao<0:continue
				for AN in C(R(Ao,12-r-s-t)+1):
					AO=AN+t+s+r
					if AO==0:continue
					AP=g[12]//(g[12-AO]*g[AN]*g[t]*g[s]*g[r])*(1<<AO);AM.append((AP,(AN,t,s,r)))
	Ap,A1=[],0
	for(AP,_)in AM:A1+=AP;Ap.append(A1)
	Aq=A1//2==AG[Ai]['cells']['4']
	def BT(rng_loc):A=rng_loc;G=B3.bisect_left(Ap,A.randrange(A1)+1);B,C,D,E=AM[G][1];F=[1]*B+[2]*C+[3]*D+[4]*E+[0]*(12-B-C-D-E);A.shuffle(F);return[B*(1 if A.getrandbits(1)else-1)if B else 0 for B in F]
	Ar=M.build_exact_int_geom(AH)[0];BU=random.Random(42);As=random.Random(20261121);A2=AS=L;A3=K;A4=0;i=0;At,Au,AT,AU,a,b=[],[],[],[],[],[]
	for d in e[AE]:
		l,F,AV,Av=d[0],M.b62d(d[1]),M.b62d(d[2]),M.b62d(d[3]);AW=F.bit_length();At.append(AW);Au.append(l);BV=X(3,-1,F);AX=[1]
		for _ in C(5):AX.append(AX[-1]*AV%F)
		Aw=[D(M.ZK_NUM[B][A]*AX[A]for A in C(6))*BV%F for B in C(6)];U=Aw+[-Av*A%F for A in Aw];Ax=X(U[0],-1,F);AY=[[F if A==0 else 0 for A in C(12)]]+[[-U[A]*Ax%F-(F if-U[A]*Ax%F>F//2 else 0)if B==0 else 1 if B==A else 0 for B in C(12)]for A in C(1,12)];DESC.bareiss_lll_12d(AY,Ar,1,1,J,11,40,(9,10));N=[[AY[B][A]for B in C(12)]for A in C(12)]
		if I(AK(N))!=F:A2=J
		for V in C(12):
			m=[N[A][V]for A in C(6)];A5=[N[6+A][V]for A in C(6)]
			if(_eval_zk_mod(m,AV,F)-Av*_eval_zk_mod(A5,AV,F))%F!=0:A2=J
		A6=[N[A][0]+N[A][1]for A in C(12)];Ay,Az=BR(A6[:6],A6[6:])
		if Ay%F!=0 if l=='f'else Az%F!=0:AS=J
		BW,BX=AL(A6[:6],A6[6:],L);A3=B(A3,I(log2(Ay)-BW),I(log2(Az)-BX));A7=(log2(F)+BS)/12.;A8=AW if l=='f'else K;A9=AW if l=='g'else K;BY=D(A*M.rho((48.*A7+B-A8)/59.)*M.rho((12.*A7+AJ+C-A9)/59.)for(A,B,C)in DESC.QBINS);AZ=[];A_=[]
		for _ in C(60):
			u=BT(BU);T=[f(N[A],u)for A in C(12)];O=B(I(A).bit_length()for A in T);i=B(i,O)
			if O>=48:A4+=1
			U,v=AL(T[:6],T[6:],L);A_.append((U,v));a.append(U-48.*A7);b.append(v-12.*A7-AJ);AZ.append(M._rho_fast((U-A8)/59.)*M._rho_fast((v-A9)/59.))
		DESC._SQ_NORMS_CACHE[l,F]=A_;DESC._SQ_BASIS_CACHE[l,F]=AY;AT.append(H(D(AZ)/A(AZ)/B(BY,1e-300),2))
		for B0 in(16,64,128):
			BZ=log2(.5*(pi**6/72e1)*B0**12);B1=(log2(F)+BZ)/12.;Ba=D(A*M._rho_fast((48.*B1+B-A8)/59.)*M._rho_fast((12.*B1+AJ+C-A9)/59.)for(A,B,C)in DESC.QBINS);Aa=[]
			for _ in C(32):
				B2=[As.gauss(K,G)for A in C(12)];Bb=sqrt(D(A*A for A in B2));Bc=B0*As.random()**(G/12.);u=[P(H(A*Bc/Bb))for A in B2]
				if not W(u):u[0]=1
				T=[f(N[A],u)for A in C(12)];O=B(I(A).bit_length()for A in T);i=B(i,O)
				if O>=48:A4+=1
				U,v=AL(T[:6],T[6:],L);Aa.append(M._rho_fast((U-A8)/59.)*M._rho_fast((v-A9)/59.))
			AU.append(D(Aa)/A(Aa)/B(Ba,1e-300))
	a.sort();b.sort()
	def AA(arr,qv):C=arr;return H(C[R(A(C)-1,B(0,ceil(qv*A(C))-1))],2)
	B4=j(a[R(A(a)-1,floor(B/6.*A(a)))]>=DESC.QBINS_LO[B][0]and b[R(A(b)-1,floor(B/6.*A(b)))]>=DESC.QBINS_LO[B][1]for B in C(6));B5=[AA(a,(A+1)/6.)for A in C(6)];B6=[AA(b,(A+1)/6.)for A in C(6)];B7=j(B5[A]<=DESC.QBINS[A][1]and B6[A]<=DESC.QBINS[A][2]for A in C(6));B8=.1,.25,.5,.75,.9,G;n=Ab=L;Ac=0;AB=0;S=[0,0];E=M.P_BN254;Bd=X(3,-1,E);Be=[-A%E for A in M.G_LEAD_COEFFS];B9=M._pinv_h(Be,E)
	def Bf(a12,b12):A=b12;B=a12;C=[(A+B)%E for(A,B)in c(M._pmul_h(B[0],A[0],E),M._pmul_h(M._pmul_h(B[1],A[1],E),B9,E))];D=[(A+B)%E for(A,B)in c(M._pmul_h(B[0],A[1],E),M._pmul_h(B[1],A[0],E))];return C,D
	def BA(a):
		D,F,G,H,I,J=a;R=D*D;P=2*D*F;Q=2*D*G+F*F;O=2*(D*H+F*G);M=2*(D*I+F*H)+G*G;N=2*(D*J+F*I+G*H);A=2*(F*J+G*I)+H*H;B=2*(G*J+H*I);C=2*H*J+I*I;K=2*I*J;L=J*J
		if L:K+=2*L;C-=L;B-=2*L;N+=4*L;M-=3*L
		if K:C+=2*K;B-=K;A-=2*K;M+=4*K;O-=3*K
		if C:B+=2*C;A-=C;N-=2*C;O+=4*C;Q-=3*C
		if B:A+=2*B;N-=B;M-=2*B;Q+=4*B;P-=3*B
		if A:N+=2*A;M-=A;O-=2*A;P+=4*A;R-=3*A
		return[R%E,P%E,Q%E,O%E,M%E,N%E]
	def Bg(a12):A=a12;B=[(A+B)%E for(A,B)in c(BA(A[0]),M._pmul_h(BA(A[1]),B9,E))];C=[2*A%E for A in M._pmul_h(A[0],A[1],E)];return B,C
	def Bh(base12,exp_v):
		A=[1,0,0,0,0,0],[0]*6
		for B in bin(exp_v)[2:]:
			A=Bg(A)
			if B=='1':A=Bf(A,base12)
		return A
	for d in e[AF]:
		AC=[M.b62d(A)for A in d[0].split()];Bi=[M.b62d(A)for A in d[1].split()];BB=[Bi[A*12:(A+1)*12]for A in C(6)];Bj=Bh(([1,0,0,0,0,0],[A%E for A in AC]),M.R_BN254)
		if Bj[1]!=[0]*6 or not W(AC):Ab=J
		BC=[[0]*12 for A in C(6)]
		for V in C(12):
			m=[BB[A][V]for A in C(6)];Bk=[D(m[A]*M.ZK_NUM[A][B]for A in C(6))*Bd%E for B in C(6)];Bl=M._pmul_h(AC,Bk,E);Ad=[3*A%E for A in Bl];Ad=[A-E if A>E//2 else A for A in Ad]
			for BD in C(6):
				BE=D(Aj[BD][A]*Ad[A]for A in C(6))
				if BE%3!=0:n=J
				BC[BD][V]=BE//3
		N=BB+BC
		if I(AK(N))!=E**6:n=J
		if not DESC.verify_bareiss_910_cert([[N[B][A]for B in C(12)]for A in C(12)],Ar,0xa8ccdee3ccdbd36d,1):n=J
		for V in C(12):
			m=[N[A][V]for A in C(6)];A5=[N[6+A][V]for A in C(6)]
			if M._pmul_h(AC,Al(m,E),E)!=Al(A5,E):n=J
			w=B(I(A).bit_length()for A in m);O=B(I(A).bit_length()for A in A5);S[0]=B(S[0],w);S[1]=B(S[1],O)
			if w>=128 or O>=160:AB+=1
		Ae=[[N[B][A]for B in C(12)]for A in C(12)]
		for T in[Ae[A]+[]for A in C(12)]+[[A+D*B for(A,B)in c(Ae[A],Ae[B])]for A in C(12)for B in C(A+1,12)for D in(1,-1)]:
			w=B(I(A).bit_length()for A in T[:6]);O=B(I(A).bit_length()for A in T[6:]);S[0]=B(S[0],w);S[1]=B(S[1],O)
			if w>=128 or O>=160:AB+=1
		Ac+=1
	from fractions import Fraction as x;BF=[[x(A,3)for A in A]for A in M.ZK_NUM]
	def Bm(a,b):
		A=[x(0)]*11
		for E in C(6):
			for B in C(6):A[E+B]+=a[E]*b[B]
		for D in C(10,5,-1):
			F=A[D]
			if F:
				for B in C(6):A[D-6+B]-=F*M.H_COEFFS[B]
				A[D]=x(0)
		return A[:6]
	def Af(p):return[P(D(Aj[B][A]*(3*p[A])for A in C(6)))//3 for B in C(6)]
	AD=[[Af(Bm(BF[A],BF[B]))for B in C(6)]for A in C(6)];Ag=B(D(I(AD[B][D][A])for B in C(6)for D in C(6))for A in C(6));p=sqrt(B(D(D(I(AD[C][A][B])for C in C(6))**2 for B in C(6))for A in C(6)));Bn=Af([x(A)for A in M.W_COEFFS]);Bo={A:Af([x(A)for A in M.F_REC_COEFFS[A]])for A in(0,2,4,6,8)};Bp=D(B(D(I(D(Bo[E][A]*AD[A][F][B]for A in C(6)))for F in C(6))for B in C(6))for E in(0,2,4,6,8));BG=B(D(I(D(Bn[A]*AD[A][E][B]for A in C(6)))for E in C(6))for B in C(6));BH=log2(Bp)+7.*log2(Ag)+384.;BI=log2((M.U_BN254+1)*BG+3.)+log2(Ag)+96.;BJ=log2(((M.U_BN254+1)*BG+2.)*2.**256+2.**320)+log2(Ag);BK=H(6.*(log2(p)+BH),2);BL=H(6.*(log2(p)+BI),2);BM=H(6.*(log2(p)+BJ),2)
	def Ah(rb):return D((5-A)**2*(24*ceil((A+1)*rb/64.)**2+16*ceil((A+1)*rb/64.)*(ceil(A*rb/64.)if A else 1)+60*ceil((A+1)*rb/64.))for A in C(5))
	y=ceil(BK/64.);z=ceil(BL/64.);A0=ceil(BM/64.);BN=B(Ah(log2(p)+BH)+Ah(log2(p)+BI)+450000,Ah(log2(p)+BJ)+150000);BO=B(4*(y+z)+4170*(y+z)+18990+41*y*(6*y+10)+41*z*(6*z+10),4*A0+4170*A0+9495+41*A0*(6*A0+10));BP=A4==0 and AB==0 and i<48 and S[0]<128 and S[1]<160 and y<=40 and z<=16 and A0<=32 and BN<DESC.NORMS and BO<DESC.TDIV;Bq=Aq and AS and A3<1e-08 and j(A>=G for A in AT)and B4 and B7 and R(AU)>=G and Ac==24 and A(e[AE])==24 and A(e[AF])==24;return Y(ok=A2 and n and Ab and Bq and BP,prenorm_gate_uniform_ok=BP,sq_gate_max_cb=i,bt_gate_max_ab=S,sq_gate_fails=A4,bt_gate_fails=AB,sq_nf_hi_bits=BK,sq_ng_hi_bits=BL,bt_ng_hi_bits=BM,gate_norms_wc=BN,gate_tdiv_wc=BO,all_24_sq_reduced_live_by_bareiss_910=A2,all_24_boot_bareiss_910_certified=n,boot_gt_subgroup_ok=Ab,cells4_exact_cardinality_ok=Aq,special_q_count=A(e[AE]),special_q_sides=Au,special_q_bits=At,exact_side_divisibility_ok=AS,boot_count=A(e[AF]),boot_candidates_gated=144*Ac,exact_int_vs_fp_max_err_bits=H(A3,12),paired_joint_smooth_ratios_r4=AT,hi_radius_R16_128_min_paired_ratio=H(R(AU),2),cf_sextiles_obs=B5,cg_sextiles_obs=B6,cf_quantiles_p10_25_50_75_90_max=[AA(a,A)for A in B8],cg_quantiles_p10_25_50_75_90_max=[AA(b,A)for A in B8],qbins_hi_6_of_6_ok=B7,qbins_lo_6_of_6_ok=B4)
def d(log2U,Lf=64.,Lg=64.,Nf=373.92,Ng=462.41,excess=.105,t_dense=.8):
	A=t_dense;J=excess*2.**log2U;E=R(A*R(Lf,Lg),B(8.,log2(J/25.)+log2(3.)));F=K
	for(L,N)in((Nf/Lf,Lf),(Ng/Lg,Lg)):
		D=E/N
		if D>=A:continue
		G=(A-D)/2e2
		for O in C(200):I=D+G*(O+.5);F+=M.kappa_rho(L,I)*G/I
	return H(E,4),H(F,6)
def verify_live_filtsim_z6(log2U=13,seed=20261120,W_target=19,check_kernel=J,export_hx=J,texc_abs=S,drop_to=S,exc_override=S):
	BY=exc_override;BZ=texc_abs;Ba=export_hx;Bb=W_target;AI=check_kernel;AV=random.Random(seed);Bc=k.log(2.);u,v,Cf,Cg,Bd=64.,64.,373.92,462.41,.105 if BY is S else BY;B2=(1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1);Be={(1,0):(1,0),(0,1):(1,-1),(-1,1):(0,-1),(-1,0):(-1,0),(0,-1):(-1,1),(1,-1):(0,1)}
	def An(x,y):return x[0]*y[0]-x[1]*y[1],x[0]*y[1]+x[1]*y[0]+x[1]*y[1]
	def V(a,b):
		if a>=0 and b>=0 or a<=0 and b<=0:return a,b,0
		if I(a)<=I(b):return 0,a+b,-a
		return a+b,0,b
	Bf={(A,B):(V(A,B)[0]!=0)+(V(A,B)[1]!=0)+(V(A,B)[2]!=0)for A in C(-6,7)for B in C(-6,7)};Ch={(A,B):I(V(A,B)[0])+I(V(A,B)[1])+I(V(A,B)[2])for A in C(-6,7)for B in C(-6,7)};Ci={(A,D):B(I(V(A,D)[0]),I(V(A,D)[1]),I(V(A,D)[2]))for A in C(-6,7)for D in C(-6,7)}
	def w(v):A=Bf.get(v);return A if A is not S else(V(v[0],v[1])[0]!=0)+(V(v[0],v[1])[1]!=0)+(V(v[0],v[1])[2]!=0)
	def Bg(v):A=Ch.get(v);return A if A is not S else I(V(v[0],v[1])[0])+I(V(v[0],v[1])[1])+I(V(v[0],v[1])[2])
	def Cj(v):A=Ci.get(v);return A if A is not S else B(I(V(v[0],v[1])[0]),I(V(v[0],v[1])[1]),I(V(v[0],v[1])[2]))
	def Ao(v):return v in Be
	B4,B5=Cf/u,Cg/v;Bh=2.**u/(u*Bc);Ck=2.**v/(v*Bc);Bi=Bh+Ck;Cl=Bh/Bi;q=1<<log2U;Bj=P(H(q*Cl));Cm=q-Bj;i=P(H(Bd*q));AW=.8;B6=R(AW*R(u,v),B(8.,log2(i/25.)+log2(3.)));B7=M._primes_upto(P(floor(2.**B6)));Cn=(A(B7)+5)//6;AJ=q+2*Cn;Ap=400;AX=[AW+(G-AW)*(A+.5)/Ap for A in C(Ap)];AK,AL=[],[];B8=B9=K
	for b in AX:B8+=2.**(u*(b-G))/b;B9+=2.**(v*(b-G))/b;AK.append(B8);AL.append(B9)
	AK=[A/B8 for A in AK];AL=[A/B9 for A in AL];Co=[M.kappa_rho(B4,A)for A in AX];Cp=[M.kappa_rho(B5,A)for A in AX];A7=[K]*AJ;Aq=[K]*AJ;r=0;Bk=(G-AW)/Ap;AM=B3.bisect_left;Ar=AV.random;As=Ap-1;Cq=[AM(AK,A/512.)for A in C(512)];Cr=[AM(AK,(A+1)/512.)for A in C(512)];Cs=[AM(AL,A/512.)for A in C(512)];Ct=[AM(AL,(A+1)/512.)for A in C(512)];Bl=Bd*Bi/i
	for _ in C(Bj):A0=Ar();m=P(A0*512.);n=AM(AK,A0,Cq[m],Cr[m]);n=As if n>As else n;b=AX[n]+(Ar()-.5)*Bk;o=Bl*Co[n]/2.**(u*b);A7[r]=G if o>G else o;Aq[r]=u*b;r+=1
	for _ in C(Cm):A0=Ar();m=P(A0*512.);n=AM(AL,A0,Cs[m],Ct[m]);n=As if n>As else n;b=AX[n]+(Ar()-.5)*Bk;o=Bl*Cp[n]/2.**(v*b);A7[r]=G if o>G else o;Aq[r]=v*b;r+=1
	Bm=[]
	for(BA,At)in((B4,u),(B5,v)):
		for Q in C(0,A(B7),6):AN=B7[Q];T=R(G,6.*M.kappa_rho(BA,log2(AN)/At)/AN);A7[r]=T;Aq[r]=log2(AN);Bm.append((r,T,AN));r+=1
	AO=Bn=K
	for(BA,At)in((B4,u),(B5,v)):
		Bo=B6/At;Bp=(AW-Bo)/2e2
		for Q in C(200):
			b=Bo+Bp*(Q+.5);Bq=M.kappa_rho(BA,b)*Bp/b;AO+=Bq
			if At*b<=28.:Bn+=Bq
	Cu=[A for A in C(q)if A7[A]>=.2];BB=[A for A in C(q)if A7[A]<.2];Au=[];AP=K
	for Q in BB:AP+=A7[Q];Au.append(AP)
	def Br(lam):
		A=lam
		if A<3e1:
			E=exp(-A);C=G;D=0
			while L:
				C*=AV.random()
				if C<=E:return D
				D+=1
		return B(0,P(H(A+sqrt(A)*AV.gauss(K,G))))
	c=1000000009;Bs=A6(A for B in C(2,50)for A in[X(B,(c-1)//6,c)]if(A*A-A+1)%c==0)
	def A8(v):return(v[0]+v[1]*Bs)%c
	A9=AV.getrandbits
	if AI:
		Cv=c-1;A1=[];Cw=A1.append
		for _ in C(AJ):
			BC=A9(30)
			while BC>=Cv:BC=A9(30)
			Cw(1+BC)
	else:A1=S
	F=[];O=[t()for A in C(AJ)];Av=AV.random;Cx=Ce.partial(M.rand_below,A9);BD=B3.bisect_left;Bt=A(BB)-1;Cy=k.log;Cz=[(A,A7[A])for A in Cu];Bu=[{}for A in C(i)]
	def C_(d,c,mv):
		if c in d:
			A=d[c];B=A[0]+mv[0],A[1]+mv[1]
			if B==(0,0):del d[c]
			else:d[c]=B
		else:d[c]=mv
	for(E,T,AN)in Bm:
		if T<=K:continue
		D0=G/AN;Bv=G/k.log1p(-T)if T<.999999 else K;N=-1
		while L:
			N=N+1 if Bv==K else N+1+P(Cy(Av()or 1e-300)*Bv)
			if N>=i:break
			Z=1
			while Av()<D0:Z+=1
			Bw=B2[Cx(6)];C_(Bu[N],E,(Z*Bw[0],Z*Bw[1]))
	D1=Bf.get;D2=[BD(Au,A*AP/4096.)for A in C(4096)];D3=[BD(Au,(A+1)*AP/4096.)for A in C(4096)];D4=F.append
	for N in C(i):
		f=Bu[N]
		for(E,D5)in Cz:
			if Av()<D5:
				AA=A9(3)
				while AA>=6:AA=A9(3)
				AB=B2[AA]
				if E in f:
					AY=f[E];m=AY[0]+AB[0],AY[1]+AB[1]
					if m==(0,0):del f[E]
					else:f[E]=m
				else:f[E]=AB
		for _ in C(Br(AP)):
			A0=Av();Bx=P(A0*4096.);By=BD(Au,A0*AP,D2[Bx],D3[Bx]);AA=A9(3)
			while AA>=6:AA=A9(3)
			AZ=BB[Bt if By>Bt else By];AB=B2[AA]
			if AZ in f:
				AY=f[AZ];m=AY[0]+AB[0],AY[1]+AB[1]
				if m==(0,0):del f[AZ]
				else:f[AZ]=m
			else:f[AZ]=AB
		Bz=0
		for o in f.values():B_=D1(o);Bz+=B_ if B_ is not S else w(o)
		D6=AO+Bz
		if AI:
			Aa=0
			for(D7,o)in f.items():Aa+=(o[0]+o[1]*Bs)%c*A1[D7]
			Aa=-Aa%c
		else:Aa=0
		D4([f,1,AO,AO,D6,L,Aa])
		for E in f:O[E].add(N)
	g={A for A in C(AJ)if O[A]}
	def BE(nalive,stack=S,seeds=S):
		K=seeds;L=stack;M=nalive;C=A;D=O;U=F;N=g;V=N.discard;H=[A for A in N if C(D[A])==1]if K is S else AH(K);X=H.pop;Z=H.append
		while H:
			E=X();P=D[E]
			if C(P)!=1:continue
			Q=A6(iter(P));G=U[Q]
			if not G[5]:continue
			B=G[0]
			if L is not S:
				if W(C(D[A])<2 for A in B if A!=E):continue
				if A8(B[E])==0:continue
				L.append((E,Y(B),G[6]))
			G[5]=J;M-=1
			for I in B:
				R=D[I];R.discard(Q);T=C(R)
				if T==1:Z(I)
				elif T==0:V(I)
			B.clear()
		return M
	d=BE(i);Aw=A(g);D8=t(g);Ab=[];C0=0;Ac=B(6 if Ba else 2,P(M.TEXC_REL*q))if BZ is S else B(2,P(BZ));D9=d-Aw
	while d-Aw>Ac:
		C0+=1;AQ=AH(C(i))
		def Ax(x):
			while AQ[x]!=x:AQ[x]=AQ[AQ[x]];x=AQ[x]
			return x
		for E in g:
			C1=O[E]
			if A(C1)==2:
				DA,DB=C1;C2,C3=Ax(DA),Ax(DB)
				if C2!=C3:AQ[C2]=C3
		BF={}
		for Q in C(i):
			N=F[Q]
			if N[5]:C4=Ax(Q);BF[C4]=BF.get(C4,K)+N[4]
		C5=l(BF.items(),key=lambda kv:-kv[1]);C6=d-Aw-Ac;DC=B(1,R(C6//2+1,B(1,A(C5)//100)));DD={A for(A,B)in C5[:DC]};C7=J
		for Q in C(i):
			N=F[Q]
			if N[5]and Ax(Q)in DD:
				AC=N[0]
				if W(A(O[B])<2 for B in AC):continue
				N[5]=J;d-=1;C7=L;AD=[]
				for a in AC:
					Ad=O[a];Ad.discard(Q);Ae=A(Ad)
					if Ae==1:AD.append(a)
					elif Ae==0:g.discard(a)
				AC.clear()
				if AD:d=BE(d,stack=Ab,seeds=AD)
				if d-A(g)<=Ac:break
		if not C7:
			C8=l([(F[B][4],B)for B in C(i)if F[B][5]and j(A(O[B])>=2 for B in F[B][0])],reverse=L)
			if not C8:break
			for(_,Q)in C8[:B(1,C6//2)]:
				N=F[Q]
				if not N[5]:continue
				AC=N[0]
				if W(A(O[B])<2 for B in AC):continue
				N[5]=J;d-=1;AD=[]
				for a in AC:
					Ad=O[a];Ad.discard(Q);Ae=A(Ad)
					if Ae==1:AD.append(a)
					elif Ae==0:g.discard(a)
				AC.clear()
				if AD:d=BE(d,stack=Ab,seeds=AD)
				if d-A(g)<=Ac:break
		Aw=A(g)
	C9=A(D8-(g|{A for(A,B,B)in Ab}));BG=0
	if AI:
		CA={A:A1[A]for A in g}
		for(Ay,CB,DE)in B1(Ab):
			BH=A8(CB[Ay]);BI=D(A8(B)*CA[A]for(A,B)in CB.items()if A!=Ay)%c;CC=-(DE+BI)*X(BH,-1,c)%c;CA[Ay]=CC
			if CC!=A1[Ay]:BG+=1
	AR,CD=64,255;A2=D(F[A][4]for A in C(i)if F[A][5])
	def AS(c):
		B=A(O[c])
		if B<=2:return h(B-3)
		C=1e18
		for D in O[c]:
			if Ao(F[D][0][c])and F[D][4]<C:C=F[D][4]
		return h(B-2)*C
	A3=[(AS(B),B)for B in C(AJ)if 1<=A(O[B])<=AR];z.heapify(A3);BJ=0;Af=[];DF=t(g)
	while A3 and A2/B(1,d)<Bb:
		DG,E=z.heappop(A3);BK=A(O[E])
		if BK==0 or BK>AR:continue
		CE=AS(E)
		if CE>DG+1e-09:z.heappush(A3,(CE,E));continue
		if BK==1:
			Ag=A6(iter(O[E]));Ah=F[Ag][0]
			if not Ao(Ah[E])or W(A(O[B])<2 for B in Ah if B!=E):continue
			Af.append((E,Y(Ah),F[Ag][6]));F[Ag][5]=J;d-=1;A2-=F[Ag][4]
			for a in Ah:
				O[a].discard(Ag)
				if 1<=A(O[a])<=AR:z.heappush(A3,(AS(a),a))
			Ah.clear();continue
		Ai=-1;CF=1e18
		for e in O[E]:
			if Ao(F[e][0][E])and F[e][4]<CF:CF=F[e][4];Ai=e
		if Ai<0:continue
		T=F[Ai];AE=T[0];CG=Be[AE[E]];CH=[A for A in O[E]if A!=Ai];AT=L;BL=-T[4];Aj={}
		for Q in CH:
			N=F[Q];A4=An(N[0][E],CG);Ak=w(A4)
			if N[1]+Bg(A4)*T[1]>CD:AT=J;break
			BL+=T[2]if Ak==1 else Ak*T[3];x=N[0]
			for(U,BM)in AE.items():
				p=x.get(U);y=An(A4,BM);s=(-y[0],-y[1])if p is S else(p[0]-y[0],p[1]-y[1])
				if Cj(s)>CD:AT=J;break
				BL+=w(s)-(0 if p is S else w(p))
				if U!=E:
					if p is S:Aj[U]=Aj.get(U,0)+1
					elif s==(0,0):Aj[U]=Aj.get(U,0)-1
			if not AT:break
		if AT and W(A(O[B])-1+Aj.get(B,0)<=0 for B in AE if B!=E):AT=J
		if not AT:continue
		if A2+BL>M.W_ROW*B(1,d-1):break
		Af.append((E,Y(AE),T[6]))
		for Q in CH:
			N=F[Q];x=N[0];A4=An(x[E],CG);Ak=w(A4);N[1]+=Bg(A4)*T[1];CI=T[2]if Ak==1 else Ak*T[3];N[2]+=CI;N[3]+=T[3];A2+=CI
			if AI:N[6]=(N[6]-A8(A4)*T[6])%c
			for(U,BM)in AE.items():
				p=x.get(U);y=An(A4,BM)
				if p is S:s=-y[0],-y[1];x[U]=s;O[U].add(Q);A2+=w(s)
				else:
					s=p[0]-y[0],p[1]-y[1];A2+=w(s)-w(p)
					if s==(0,0):
						del x[U];O[U].discard(Q)
						if 1<=A(O[U])<=AR:z.heappush(A3,(AS(U),U))
					else:x[U]=s
			N[4]=N[2]+D(w(A)for A in x.values())
			for U in x:
				if A(O[U])<=AR:z.heappush(A3,(AS(U),U))
			BJ+=1
		T[5]=J;d-=1;A2-=T[4]
		for a in AE:
			O[a].discard(Ai)
			if 1<=A(O[a])<=AR:z.heappush(A3,(AS(a),a))
		AE.clear()
	AF=[A for A in C(i)if F[A][5]];Az={B for A in AF for B in F[A][0]};CJ=A(DF-(Az|{A for(A,B,B)in Af}));BN=0
	if AI:
		CK={A:A1[A]for A in Az}
		for(A_,CL,DH)in B1(Af):
			BH=A8(CL[A_]);BI=D(A8(B)*CK[A]for(A,B)in CL.items()if A!=A_)%c;CM=-(DH+BI)*X(BH,-1,c)%c;CK[A_]=CM
			if CM!=A1[A_]:BN+=1
	BO,DI=M.C_UNIT_5,M.C_GEN_1;CN=Bn/B(AO,1e-12);AU=A(AF);BP=0
	if AI:
		for e in AF:
			if(D(A8(B)*A1[A]for(A,B)in F[e][0].items())+F[e][6])%c!=0:BP+=1
	DJ=l([(A(O[B]),B)for B in C(q)if O[B]]);AG={};Al={};BQ={};BR=0
	for(_,E)in DJ:
		CO=BQ.get(E,G);DK=l([(F[A][4],A)for A in O[E]if A not in AG and Ao(F[A][0][E])])
		for(_,e)in DK:
			Am=K
			for A5 in F[e][0]:
				if A5!=E and A5 in Al and Al[A5]>Am:Am=Al[A5]
			Z=Am+.5*(CO-Am)
			if Am<Z<CO:
				AG[e]=E;Al[E]=Z;BR+=1
				for A5 in F[e][0]:
					if A5!=E and BQ.get(A5,G)>Z:BQ[A5]=Z
				break
	BS=AU-BR;BT=CP=CQ=CR=CS=K
	for e in AF:
		DL=AG.get(e,-1);BU=CT=BV=0;B0=K
		for(E,CU)in F[e][0].items():
			BW=Aq[E];DM=E==DL
			for b in V(CU[0],CU[1]):
				Z=I(b)
				if Z==0:continue
				BT+=G
				if Z==1:CP+=G
				CV=(BO*Z if Z<=3 else M.C_M4_TG if Z==4 else M.C_SCALE_TG)if M.TG_CSR_ON else BO*Z if Z<=4 else DI;CQ+=CV
				if not DM:
					B0+=CV
					if Z<=4 and BW<=28.:
						if BW<=14.:BU+=Z
						elif BW<=18.25:CT+=Z
						else:BV+=Z
		BX=F[e][3];B0+=BX*BO
		if CN>K and BX>K:BV+=Br(BX*CN)
		CW=BU//4;DN=BU-4*CW;CX=CT+DN;CY=CX//3;DO=CX-3*CY;DP=(BV+DO)//2;DQ=(3*CW+2*CY+DP)*BO;CR+=B0;CS+=B0-DQ
	DR=CP/B(BT,G);DS=CQ/B(BT,G);CZ=CS/B(CR,1e-12);Ca=A2/B(1,AU);Cb=Y(ok=BP==0 and C9==0 and CJ==0 and BG==0 and BN==0 and AU>0 and BS>0 and BJ>0 and Ca<=M.W_ROW and CZ<M.TAB_R_CAP,passes=C0,s0=D9,log2U=log2U,seed=seed,W_target=Bb,initial_rows=i,texc=Ac,ncols=A(Az),surplus=AU-A(Az),nrec=BR,N_sw=AU,N_l=BS,N_sw_U=H(AU/q,6),N_l_U=H(BS/q,6),avg_w=H(Ca,2),merges=BJ,w_mid=H(AO,4),lsmall=H(B6,3),exp_unit=H(DR,5),k5_exp=H(DS,4),tab_r=H(CZ,5),kernel_errors=BP,post_peel_cols_lost=C9,post_merge_cols_lost=CJ,repurge_stack_len=A(Ab),merge_stack_len=A(Af),repurge_backsub_errors=BG,merge_backsub_errors=BN)
	if Ba:Cc=l([(Al[AG[A]],AG[A],A)for A in AF if A in AG]);Cd=[B for(A,B,A)in Cc];DT=t(Cd);DU=[A for A in AF if A not in AG];g=l({B for A in AF for B in F[A][0]});DV=[A for A in g if A not in DT];DW=[(A,F[B][0][A],[(B,C)for(B,C)in F[B][0].items()if B!=A])for(C,A,B)in Cc];DX=[[(A,B)for(A,B)in F[A][0].items()]for A in DU];Cb['hx_export']=Y(rec_order=Cd,recorded_pivots=DW,live_col_set=DV,live_rows_full=DX)
	return Cb
def verify_trim_pairs():
	a=2.**M.log2_U_z6(M.OP['lf'],M.OP['lg']);U=M.NU_SW_CAP*a;d=M.W_ROW;n=64.*U*d+1e1*U*(d*M.K5_CAP+364.+286.)+286e2*U;o=U*(2.*d*M.K5_CAP*M.TAB_R_CAP+364.+286.);p=M.NC27*a;b=[A*a*(o+A*a*(728.+M.DS))for A in(1e-12,1e-10,.25*M.NC27,.5*M.NC27,.75*M.NC27,M.NC27)];q=j(b[A]<=b[A+1]for A in C(A(b)-1))and b[-1]<=p*(o+p*(728.+M.DS))+1.;Q=random.Random(20261204);B=1000000009;A4=A6(A for C in C(2,50)for A in[X(C,(B-1)//6,B)]if(A*A-A+1)%B==0);E,N=20,1020;r=[Q.randrange(1,B)for A in C(E)];s=[Q.randrange(1,B)for A in C(5)];V=[[0]*E for A in C(N)];T=[[0]*5 for A in C(N)];A7=X(s[4],B-2,B)
	for J in C(N):
		A8=[J,(J+1)%E,(J+2)%E]if J<E else Q.sample(C(E),Q.randrange(2,6))
		for F in t(A8):e,u=Q.randrange(-3,4),Q.randrange(-3,4);e=e or(0 if u else 1);V[J][F]=(e+u*A4)%B
		for W in C(4):T[J][W]=Q.randrange(B)
		T[J][4]=-(D(V[J][A]*r[A]for A in C(E))+D(T[J][A]*s[A]for A in C(4)))*A7%B
	A9=[Q.randrange(1,B)for A in C(N)];Z=[[0]*E for A in C(E)];f=[[0]*5 for A in C(E)]
	for J in C(N):
		AA=A9[J];v=V[J];w=[(A,v[A])for A in C(E)if v[A]]
		for(F,AB)in w:
			x=AA*AB%B
			for(y,AC)in w:Z[F][y]=(Z[F][y]+x*AC)%B
			for W in C(5):f[F][W]=(f[F][W]+x*T[J][W])%B
	z=j(Z[A][B]==Z[B][A]for A in C(E)for B in C(E));G=[Z[A]+[-f[A][C]%B for C in C(5)]for A in C(E)];K=0
	for F in C(E):
		R=A6((A for A in C(K,E)if G[A][F]),S)
		if R is S:continue
		G[K],G[R]=G[R],G[K];g=X(G[K][F],B-2,B);G[K]=[A*g%B for A in G[K]]
		for O in C(E):
			if O!=K and G[O][F]:h=G[O][F];G[O]=[(G[O][A]-h*G[K][A])%B for A in C(E+5)]
		K+=1
	A0=[[G[A][E+B]for B in C(5)]for A in C(E)];AD=[[(D(V[A][B]*A0[B][F]for B in C(E))+T[A][F])%B for F in C(5)]for A in C(N)];P=0;I=[A[:]for A in AD];i=[]
	for F in C(5):
		R=A6((A for A in C(P,N)if I[A][F]),S)
		if R is S:continue
		I[P],I[R]=I[R],I[P];g=X(I[P][F],B-2,B);I[P]=[A*g%B for A in I[P]]
		for O in C(N):
			if O!=P and I[O][F]:h=I[O][F];I[O]=[(I[O][A]-h*I[P][A])%B for A in C(5)]
		i.append(F);P+=1
	l=[A for A in C(5)if A not in i];c=[0]*5
	if A(l)==1:
		c[l[0]]=1
		for(AE,F)in A5(i):c[F]=-I[AE][l[0]]%B
	A1=[D(A0[E][A]*c[A]for A in C(5))%B for E in C(E)];A2=D(1 for A in C(N)if(D(V[A][B]*A1[B]for B in C(E))+D(T[A][B]*c[B]for B in C(5)))%B);m={A1[A]*X(r[A],B-2,B)%B for A in C(E)};A3=z and K==E and P==4 and A2==0 and A(m)==1 and 0 not in m;AF=M.K5_LLA==1. and M.TAB_R_CAP==1. and n<2.**57 and q and A3;return Y(ok=AF,mode='unconditional_cauchy_binet_gram_operator',h_trim_premise_eliminated=L,custom_post_merge_drop_eliminated=L,k5_lla_removed=M.K5_LLA==1.,dropped_rows=0,merges_after_h3=0,N_M_cap_log2=H(k.log2(U),4),gram_setup_ir_log2=H(k.log2(n),4),gram_setup_budget_log2=57.,joint_bound_monotone_all_c_le_nc_ok=q,no_lower_bound_on_c_needed=L,adv_50x_z6_gram=Y(ok=A3,rows=N,cols=E,surplus_over_c=H((N-E)/E,1),dropped_rows=0,gram_symmetric=z,rank_M_gram=K,full_rank_ok=K==E,rank_R_residual=P,all_1020_rows_kernel_errors=A2,unique_true_kernel_ratio_ok=A(m)==1))
def verify_live_trim_pair(seed=901):C='kernel_errors';D='post_merge_cols_lost';import gc;A=verify_live_filtsim_z6(log2U=18,seed=seed,W_target=19,check_kernel=L,texc_abs=12);gc.collect();B=verify_live_filtsim_z6(log2U=18,seed=seed+6,W_target=19,check_kernel=L,texc_abs=12);gc.collect();return Y(ok=A[r]and B[r]and A[A3]>A[A2]and B[A3]>B[A2]and A[D]==0 and B[D]==0 and A[C]==0 and B[C]==0,mode='unmodified_h3_for_cauchy_binet_gram',u18_s901=A,u18_s907=B)
def verify_live_filtsim_ladder(seed=945):import gc;B=verify_live_filtsim_z6(log2U=17,seed=seed,W_target=19,check_kernel=L);gc.collect();D=verify_live_filtsim_z6(log2U=18,seed=seed,W_target=19,check_kernel=L);gc.collect();F=D[Z]<B[Z]and D[b]<B[b];G=[17,18,19,20,21,22,23,56.98];E=[d(A)for A in G];H=j(E[A][1]>E[A+1][1]for A in C(A(E)-1))and E[-1][1]<.25;return Y(ok=B[r]and D[r]and F and H and B[N]==B[T]and D[N]==D[T],toy_engine_check_params='64/64_exc0.105',dim_monotonic_17_to_18=F,w_mid_monotone_to_zero_ok=H,w_mid_prod_per_side_zero=L,w_mid_ladder={str(A):Y(lsmall=B,w_mid=C)for(A,(B,C))in c(G,E)},u17=B,u18=D)
def verify_c6_pgf_and_hea_campaign():
	from fractions import Fraction as a;BH=M.load_data();Ae=BH[AR];V=M.load_witnesses()['pgf_campaign'];F=V['tower'];T,U,Bg=P(F['u_t']),P(F['p_t']),h(F['wa_lll']);E,AM,A6,t,u=P(F['lb']),P(F['nA']),P(F['nB']),P(F['b_d2']),P(F['T_surv']);AN,BI=h(F['p_ecm']),P(F['miss_fb_step']);A8,b,d,Af=1<<E,1<<AM,1<<A6,1<<u;Ag,Ah,BJ,BK=F['qbins_hi_f'],F['qbins_hi_g'],F['qbins_lo_f'],F['qbins_lo_g'];BL,BM,Ai,A9=h(F['alpha_f']),h(F['alpha_g']),M.ZK_NUM,M.W_COEFFS;Aj=[-4-A if B==0 else-A for(B,A)in g(A9)];Bh=[[o(A,B)for(A,B)in A]for A in Ae[AQ]];AO=sqrt(2.);BN=M._pmul_h_q([a(A)for A in A9],[a(A)for A in Aj]);BO=M._ppow_h([0,1,0,0,0,0],U,U);Ak=M._ppow_h(BO,U,U);Al=M._ppow_h(Ak,U,U);BP=M._ppow_h(Al,U**3,U);Am=BN==[a(6)]+[a(0)]*5 and 1+T*6==U and BP==[0,1,0,0,0,0]and Ak!=[0,1,0,0,0,0]and Al!=[0,1,0,0,0,0];An=[a(A,3)for A in M.SIGMA_NUM];AP=[[a(1)]+[a(0)]*5,An]
	for _ in C(4):AP.append(M._pmul_h_q(AP[-1],An))
	Ao=Q(Q(P(3*AP[B][A])for B in C(6))for A in C(6));m=M._mh_k;Ap=k.sumprod
	def AA(p):B=Q(Ap(A,p)for A in Ao);E=Q(Ap(A,B)for A in Ao);C=m(m(p,B,44),E,88);A=-C[2]//27;D=C[0]//27-2*A;return D*D+2*A*A
	def Aq(pa2,pb2):A=pb2;B=m(A9,pa2,44);return AA((T*B[0]-A[0],T*B[1]-A[1],T*B[2]-A[2],T*B[3]-A[3],T*B[4]-A[4],T*B[5]-A[5]))//729
	def Ar(pa2,pb2):A=pa2;B=m(Aj,pb2,44);return AA((A[0]+B[0],A[1]+B[1],A[2]+B[2],A[3]+B[3],A[4]+B[4],A[5]+B[5]))//729
	def AB(xs):
		B=xs
		while A(B)>1:B=[B[C]*B[C+1]if C+1<A(B)else B[C]for C in C(0,A(B),2)]
		return B[0]if B else 1
	AC=M._primes_upto(A8);BQ=[A for A in AC if A>2048];AS=[B for(A,B)in g(BQ)if A%BI==0];As=AB(AS);BR,At,Au=AB([A for A in AC if A<=256]),AB([A for A in AC if 256<A<=2048]),AB([A for A in AC if 2048<A<=A8]);BS=At*Au;AD=M._isp;Av=M._brent;v=k.gcd;Aw=1<<2*E;Bi=d*d;BT=H(AN*1000)
	def Ax(n):
		for B in(BR,At,Au):
			while n>1:
				A=v(n,B)
				if A==1:break
				n//=A
			if n==1:return 1
		return n
	def Ay(n):
		D=0
		while L:
			A=v(n,BS)
			if A==1:break
			n//=A
			if A<65536 or AD(A):D+=1
			else:
				B=[A]
				while B:
					C=B.pop()
					if C<65536 or AD(C):D+=1
					else:E=Av(C);B.append(E);B.append(C//E)
		return D
	def BU(side,q,sp_idx,n_fac):
		B=side<<56^q<<24^sp_idx<<8^1371938854
		for D in C(n_fac):
			A=(B^D)+0x9e3779b97f4a7c15&0xffffffffffffffff;A=(A^A>>30)*0xbf58476d1ce4e5b9&0xffffffffffffffff;A=(A^A>>27)*0x94d049bb133111eb&0xffffffffffffffff
			if(A^A>>31)%1000>=BT:return J
		return L
	def Az(cof,b_a=b,b_b=d):
		E=b_b;B=cof
		if B==1:return L,[]
		if B<Aw:return B<=E,[B]if B<=E else[]
		if B>E*E or AD(B):return J,[]
		F,G=[],[B]
		while G:
			C=G.pop()
			if C==1:continue
			if C<Aw or AD(C):
				if C>E:return J,[]
				F.append(C)
				if A(F)>2:return J,[]
				continue
			H=Av(C)
			if H==C:return J,[]
			G.append(H);G.append(C//H)
		I=D(1 for A in F if A>b_a);return A(F)-I<=1 and I<=1,F
	BV=M.build_exact_int_geom(Ae)[0]
	def BW(q,s,rho):
		E=[_eval_zk_mod([1 if B==A else 0 for B in C(6)],s,q)for A in C(6)];F=X(E[0],-1,q);B=[[0]*12 for A in C(12)];B[0][0]=q
		for A in C(1,6):B[A][A]=1;B[A][0]=-E[A]*F%q
		for A in C(6):B[6+A][6+A]=1;B[6+A][0]=rho*E[A]*F%q
		DESC.bareiss_lll_12d(B,BV,121,25,J);return B,[([D(A[B]*Ai[B][E]for B in C(6))for E in C(6)],[D(A[6+B]*Ai[B][E]for B in C(6))for E in C(6)])for A in B]
	BX=[((A,1),)for A in C(12)]+[((A,1),(B,D))for A in C(12)for B in C(A+1,12)for D in(1,-1)]+[((A,1),(B,E),(D,F))for A in C(12)for B in C(A+1,12)for D in C(B+1,12)for E in(1,-1)for F in(1,-1)]
	def AT(cside,cq,av,bv):
		F=cside;B=cq;C=M._ppowmod([0,1],B,M.H_COEFFS,B)
		if A(C)<2:C+=[0]*(2-A(C))
		C[1]=(C[1]-1)%B
		for E in M._roots_mod(M._pgcd(C,M.H_COEFFS,B),B):
			I,G=_eval_zk_mod(av,E,B),_eval_zk_mod(bv,E,B)
			if G==0:continue
			D=I*X(G,-1,B)%B
			if D==0:continue
			H=_eval_poly_mod(A9,E,B)
			if F==0 and(T*H*D*D-1)%B==0 or F==1 and(D*D-4-H)%B==0:return F,B,E,D
	def A_(side,q,s,rho,b_a=b,b_b=d,first=J):
		X=first;Y=side;o,U=BW(q,s,rho);c=d=0;I=[A[0]for A in U]+[[-A for A in A[0]]for A in U];J=[A[1]for A in U]+[[-A for A in A[1]]for A in U];p,r=(Ar,Aq)if Y==0 else(Aq,Ar)
		for(t,B)in g(BX):
			if A(B)==3:R,T,e=B[0][0],B[1][0]+(0 if B[1][1]==1 else 12),B[2][0]+(0 if B[2][1]==1 else 12);D,E,K=I[R],I[T],I[e];F,G,L=J[R],J[T],J[e];N=D[0]+E[0]+K[0],D[1]+E[1]+K[1],D[2]+E[2]+K[2],D[3]+E[3]+K[3],D[4]+E[4]+K[4],D[5]+E[5]+K[5];O=F[0]+G[0]+L[0],F[1]+G[1]+L[1],F[2]+G[2]+L[2],F[3]+G[3]+L[3],F[4]+G[4]+L[4],F[5]+G[5]+L[5]
			elif A(B)==2:R,T=B[0][0],B[1][0]+(0 if B[1][1]==1 else 12);D,E=I[R],I[T];F,G=J[R],J[T];N=D[0]+E[0],D[1]+E[1],D[2]+E[2],D[3]+E[3],D[4]+E[4],D[5]+E[5];O=F[0]+G[0],F[1]+G[1],F[2]+G[2],F[3]+G[3],F[4]+G[4],F[5]+G[5]
			else:N,O=Q(I[B[0][0]]),Q(J[B[0][0]])
			if not W(N)or not W(O):continue
			f=Q(A//3 for A in m(N,N,32));h=Q(A//3 for A in m(O,O,32));V=p(f,h)
			if V<=0:continue
			i=Ax(V);j=not X and i<Af;k,Z=Az(i,b_a,b_b)
			if not j and not k:continue
			P=r(f,h)
			if P%q!=0:continue
			P//=q
			if P<=0:continue
			l=Ax(P)
			if j and l<Af:d+=1
			if k:
				u,a=Az(l,b_a,b_b)
				if u and v(V,As)==1 and v(P,As)==1 and BU(Y,q,t,A(Z)+A(a)+Ay(V)+Ay(P)):
					H=[0]*12
					for(w,x)in B:
						n=o[w]
						for b in C(12):H[b]+=n[b]if x==1 else-n[b]
					if v(AA(N)//729,AA(O)//729)==1 or M.is_ideal_primitive_oh(H[:6],H[6:]):
						if X:return(H[:6],H[6:],a,Z)if Y==0 else(H[:6],H[6:],Z,a)
						c+=1
		return S if X else(c,d)
	AU=lambda ps,qp,spy,rhp,b_a=b,b_b=d:A_(ps,qp,spy,rhp,b_a,b_b,L);AE=lambda side,q,s,rho:A_(side,q,s,rho);B0={}
	def B1(u):
		A=B0.get(u)
		if A is S:A=M.rho(u);B0[u]=A
		return A
	AV=lambda u:G if u<=G else B1(ceil(u*1024.)/1024.);AW=lambda u:G if u<=G else B1(floor(u*1024.)/1024.);B2=P(H(48*(AM-E)/(A6-E)));e=(A6-E)/48.;B3=[k.log1p(e/(E+A*e))if A<B2 else K for A in C(48)];B4=[k.log1p(e/(E+A*e))if A>=B2 else K for A in C(48)];BY=[(0,[G]),(1,B3),(1,B4),(2,DESC._conv(B3,B4))]
	def B5(m,alp):m=ceil(m);return R(G,D(C*AV((m-A*E-B*e+alp)/E)for(A,D)in BY for(B,C)in g(D)if C and A*E+B*e+A*e<=m))
	B6=lambda m:G if u>=m else R(G,B(G,u/E)*AW((floor(m)-u)/E));AX=6.*log2(T)
	def AF(side,q):F=log2(q);A=(F+1e1)/12.;I=F if side==1 else K;J=F if side==0 else K;L=D(G/6.*B5(12.*A+Ag[B]-I,BL)*B5(12.*A+AX+Ah[B]-J,BM)for B in C(6));Q=D(G/6.*B6(12.*A+BJ[B]-I)*B6(12.*A+AX+BK[B]-J)for B in C(6));M=12.*A+Ag[-1]-I;N=12.*A+AX+Ah[-1]-J;S=B(K,G-(G-AN)*((M+N)/8.+4.));O,P=M/E,N/E;T,U=B(AV(O),1e-300),B(AV(P),1e-300);V=D((AW(B(K,O-log2(A)/E))/T+AW(B(K,P-log2(A)/E))/U)/A for A in AS);return H(699.947008*L*S*B(K,G-V),2),H(1024.*R(G,Q+L),2)
	N=L;n=[];Z=L
	for((w,B7,AG,B8,AY),(AH,AI))in c(V['live_d2_chains'][:2],V['live_d2_expected'][:2]):
		O=AU(*w,b,d)
		if O is S or AG not in(O[2]if B7==0 else O[3])or not t<AG<=b<w[1]:N=Z=J;continue
		f=AT(B7,AG,O[0],O[1])
		if f is S:N=Z=J;continue
		B9,BA=AE(*f);BB,BC=AF(f[0],f[1])
		if B9!=AH[3]or BA!=AH[5]or I(BB-AH[2])>.02 or I(BC-AH[4])>.02:N=Z=J
		n.append([f[0],f[1],1,BB,B9,BC,BA]);x=AU(*f,t,t)
		if x is S or AY not in(x[2]if B8==0 else x[3])or not A8<AY<=t<AG:N=Z=J;continue
		p=AT(B8,AY,x[0],x[1])
		if p is S:N=Z=J;continue
		BD,AO=AE(*p);BE,BF=AF(p[0],p[1])
		if BD!=AI[3]or AO!=AI[5]or I(BE-AI[2])>.02 or I(BF-AI[4])>.02:N=Z=J
		n.append([p[0],p[1],2,BE,BD,BF,AO])
	for((w,BG,AZ),AJ)in c(V['live_d1_parents'][:2],V['live_d1_expected'][:2]):
		O=AU(*w,b,d)
		if O is S or AZ not in(O[2]if BG==0 else O[3])or not A8<AZ<=b<w[1]:N=J;continue
		q=AT(BG,AZ,O[0],O[1])
		if q is S:N=J;continue
		z,A0=AE(*q);A1,A2=AF(q[0],q[1])
		if z!=AJ[3]or A0!=AJ[5]or I(A1-AJ[2])>.02 or I(A2-AJ[4])>.02:N=J
		n.append([q[0],q[1],1,A1,z,A2,A0])
	for(Aa,Ab,BZ,Ba,Bb,Bc,Bd,Be)in V['live_ctrl_ideals'][:2]:
		z,A0=AE(Aa,Ab,BZ,Ba);A1,A2=AF(Aa,Ab)
		if z!=Bc or A0!=Be or I(A1-Bb)>.02 or I(A2-Bd)>.02:N=J
		n.append([Aa,Ab,0,A1,z,A2,A0])
	A3=[[P(A[0]),M.b62d(A[1]),P(A[2]),M.b62d(A[3])/1e2,M.b62d(A[4]),M.b62d(A[5])/1e2,M.b62d(A[6])]for A in(A.split()for A in V['compact_224_b62'].split(';'))]
	def A4(rs):I=rs;C=A(I);E=[A[3]for A in I];F=[A[4]for A in I];L=[A[5]for A in I];M=[A[6]for A in I];Q=D(F)/B(D(E),1e-12);S=D(F)/C;T=H(D((A-Q*B)**2 for(A,B)in c(F,E))/B(1,C-1)/B(S,1e-12),3);U=H(D((G+.5*A)**-G for A in E)/C,6);N=H(D((G+.5*A)**-G for A in E),3);J=l(A/B for(A,B)in c(F,E));O={str(A):Y(emp=H(D(A**B for B in F)/C,8),h_pgf_1_r1=H(D((G+B*(G-A))**-G for B in E)/C,8),h_pgf_05_r1=H(D((G+.5*B*(G-A))**-G for B in E)/C,8),ok=D(A**B for B in F)/C<=D((G+B*(G-A))**-G for B in E)/C and D(A**B for B in F)/C<=D((G+.5*B*(G-A))**-G for B in E)/C)for A in(K,.2,.5,.8)};return Y(n=C,mu_min=H(R(E),2),mu_max=H(B(E),2),M_min=R(F),M_max=B(F),n_zero=D(1 for A in F if A==0),nb_r1_p0=U,exp_p0_sum=N,direct_oe_p0=H(D(1 for A in F if A==0)/B(N,1e-12),4),min_M_over_mu=H(J[0],4),p05_M_over_mu=H(J[B(0,P(.05*C))],4),below_half_mu=D(1 for A in J if A<=.5),below_08_mu=D(1 for A in J if A<=.8),res_fano_v_over_m=T,mean_M_over_mu=H(D(J)/C,4),two_sided_surv_obs_over_up=H(D(M)/D(L),4),two_sided_surv_max_over_up=H(B(A/B for(A,B)in c(M,L)),4),pgf_ok=j(A[r]for A in O.values()),pgf=O)
	i,AK,AL,A5,Ac=A4(A3),A4([A for A in A3 if A[2]==1]),A4([A for A in A3 if A[2]==2]),A4([A for A in A3 if A[2]==0]),A4(n);Bf=Am and N and Z and A(A3)==224 and A(n)==8 and i['n_zero']==0 and i['mu_min']>=25. and B(i[A7],AK[A7],AL[A7],A5[A7])<3. and i[s]and AK[s]and AL[s]and A5[s]and Ac[s]and i[y]>=G and i[Ad]<G and Ac[Ad]<G;return Y(ok=Bf,unified_bareiss_910_used=L,exact_ideal_primitivity_checked=L,tower_verified=Am,live_16_usable_and_depth2_exact=N,live_4_depth2_2hop_chains_exact=Z,tower_params=Y(u_t=T,p_t=U,lb=E,nA=AM,nB=A6,b_d2=t,T_surv=u,ball_pts=1024,p_ecm=AN,miss_fb_primes=A(AS)),usable_thinning_totals=V['usable_thinning_totals'],slot_d1_vs_ctrl_M_over_mu=H(AK[y]/A5[y],4),slot_d2_vs_ctrl_M_over_mu=H(AL[y]/A5[y],4),all_224=i,slot_d1_100=AK,slot_d2_24=AL,ctrl_100=A5,live_16=Ac)
def verify_live_c6_pool_hnf_subsample(n_tot=1000,seed=20261121):
	w=M.load_data();j=w[AR];E=w[Bd];AO=j['GA'];k=[[o(A,B)for(A,B)in A]for A in j[AQ]];x,y,An,Ao,Ap,AP=M.build_exact_int_geom(j);d=Bf;l=E['wa'];z=E['wb'];m=E['ra0'];AS=E['rb0_ga'];n=l*P(H(m*m))*AP
	def AT(a,b):
		for A in C(6):
			if l*d(y[A],a)+z*d(y[A],b)<0:return J
		return L
	AU=M.is_ideal_primitive_oh
	def AV(z):return((((z-2)*z+1)*z+2)*z*z-4)*z+3
	V=[o(.4+0.9j)**A for A in C(6)]
	for _ in C(150):
		for b in C(6):
			A0=G+0j
			for O in C(6):
				if b!=O:A0*=V[b]-V[O]
			V[b]-=AV(V[b])/A0
	A1=[R(V,key=lambda r:I(r-k[A][1]))for A in C(3)];A2=lambda cs,z:D(B*z**A for(A,B)in g(cs));AW=[A2([0,-2,-1,0,1,-1],A)for A in A1];AX=[[A2(M.F_REC_COEFFS[B],A)for B in(0,2,4,6,8)]for A in A1];AY=h(M.U_BN254)
	def AZ(G):
		B=[[K]*6 for A in C(6)]
		for E in C(6):
			for A in C(E+1):F=G[E][A]-D(B[E][C]*B[A][C]for C in C(A));B[E][A]=sqrt(F)if E==A else F/B[A][A]
		return B
	def Aa(L):
		B=[[K]*6 for A in C(6)]
		for A in C(6):
			B[A][A]=G/L[A][A]
			for E in C(A):B[A][E]=-D(L[A][C]*B[C][E]for C in C(E,A))/L[A][A]
		return B
	A3=Aa(AZ(AO));A4=random.Random(seed);X=N=e=p=0;Q=[];S=[];Ab=(1,0,2,2,0,1),(1,2,0,2,1,2),(1,2,2,1,2,2);q=r=0
	def Ac(a,b):return W(D(A*B for(A,B)in c(A,a))%3==0 and D(A*B for(A,B)in c(A,b))%3==0 for A in Ab)
	while X<n_tot:
		s=[A4.gauss(0,1)for A in C(12)];A5=A4.random()**(G/12.)/sqrt(D(A*A for A in s));T=[P(H(D(A3[B][A]*s[B]*A5*m for B in C(A,6))))for A in C(6)];U=[P(H(D(A3[B][A]*s[6+B]*A5*AS for B in C(A,6))))for A in C(6)]
		if not W(T)or not W(U):continue
		A6=l*d(x,T);A7=z*d(x,U)
		if A6+A7>n:continue
		X+=1
		if 20*A6>17*n or 20*A7>17*n:continue
		if not AT(T,U):continue
		N+=1;A8=Ac(T,U);q+=A8
		if AU(T,U):
			r+=A8;e+=1;A9=AA=K
			for O in C(3):AB=D(k[O][A]*T[A]for A in C(6));AC=D(k[O][A]*U[A]for A in C(6));Z,F=AB*AB,AC*AC;Ad,Ae,Af,Ag,Ah=AX[O];Ai=(((Ah*Z+Ag*F)*Z+Af*F*F)*Z+Ae*F*F*F)*Z+Ad*F*F*F*F;Aj=F+((AY+1)*AW[O]+2.)*Z;A9+=2.*log2(I(Ai));AA+=2.*log2(I(Aj))
			Q.append(A9+M.CONTENT_BITS);S.append(AA)
		else:p+=1
	t=E['bins'];AD=D(A[2]for A in t);AE=D(A[0]*A[2]for A in t)/AD;AF=D(A[1]*A[2]for A in t)/AD;AG=N/h(X);AH=e/B(1,N);f=E['n_prim_in']/h(E['n_in']);u=D(Q)/A(Q);v=D(S)/A(S);AI=(AG-E[a])/sqrt(B(1e-12,E[a]*(G-E[a])/X));AJ=(AH-f)/sqrt(f*(G-f)/B(1,N));Ak=sqrt(D((A-u)**2 for A in Q)/B(1,A(Q)-1)/A(Q));Al=sqrt(D((A-v)**2 for A in S)/B(1,A(S)-1)/A(S));AK=(u-AE)/Ak;AL=(v-AF)/Al;i=217./729.;AM=q/h(B(1,N));AN=(AM-i)/sqrt(i*(G-i)/B(1,N));Am=I(AI)<=2.5 and I(AJ)<=2.5 and I(AK)<=2.5 and I(AL)<=2.5 and e+p==N and r==0 and I(AN)<=2.5;return Y(ok=Am,mod3_bad_cells=q,mod3_bad_frac=H(AM,4),mod3_bad_frac_exact=H(i,4),z_mod3_bad=H(AN,2),mod3_bad_but_primitive=r,zero_float_fd_and_hnf=L,region='E12_JointVor',n_samples=X,n_active=N,n_prim=e,n_nonprim=p,frac_reg=H(AG,4),frac_reg_200k=E[a],z_frac_reg=H(AI,2),prim_rate=H(AH,4),prim_rate_200k=H(f,4),z_prim_rate=H(AJ,2),mean_lnf=H(u,2),mean_lnf_200k=H(AE,2),z_lnf=H(AK,2),mean_lng=H(v,2),mean_lng_200k=H(AF,2),z_lng=H(AL,2))
def verify_live_genuine_c6_relation_filter(seed=20261120):import c6_adaptive as A;return A.verify_live_genuine_c6_relation_filter(seed=seed)
verify_live_bareiss_12d_lll=DESC.verify_live_bareiss_12d_lll
def verify_crt_sm_r2(seed=20261204):
	D=M.R_BN254;E=D*D;S=M._pmod;n=M._pgcd;I=M._ppowmod
	def N(cs,x,md):
		A=0
		for B in A4(cs):A=(A*x+B)%md
		return A
	def V(a,b,md):
		B=[0]*(A(a)+A(b)-1)
		for(C,D)in g(a):
			if D:
				for(E,F)in g(b):B[C+E]=(B[C+E]+D*F)%md
		while A(B)>1 and B[-1]==0:B.pop()
		return B
	O=random.Random(seed);A0=M._roots_mod(M.H_COEFFS,D);A1=[A*M.H_COEFFS[A]%E for A in C(1,A(M.H_COEFFS))];P=[(A-N(M.H_COEFFS,A,E)*U(N(A1,A,D),-1,D))%E for A in A0];A2=A(P)==6 and q(N(M.H_COEFFS,A,E)==0 for A in P);b=L;c=0
	for d in P:Q=((M.U_BN254+1)*N(M.W_COEFFS,d,E)+2)%E;G=M._roots_mod([Q%D,0,1],D)[0];J=(G-(G*G+Q)*U(2*G%D,-1,D))%E;b&=(J*J+Q)%E==0 and J%D!=-J%D;c+=2
	def e(a0):
		if a0==0:return 0
		if U(a0,(D-1)//2,D)!=1:return K
		A,I=D-1,0
		while A%2==0:A//=2;I+=1
		F=2
		while U(F,(D-1)//2,D)!=D-1:F+=1
		J,L,B,G=I,U(F,A,D),U(a0,A,D),U(a0,(A+1)//2,D)
		while B!=1:
			H,E=1,B*B%D
			while E!=1:E=E*E%D;H+=1
			C=U(L,1<<J-H-1,D);J,L,B,G=H,C*C%D,B*C*C%D,G*C%D
		return G
	def A3(f):
		H=[f[0],f[2],f[4],f[6],1];U=(E-1)//2
		while L:
			J=I([O.randrange(D),O.randrange(1,D)],U,H,D);J[0]=(J[0]-1)%D;M=n(J,H,D)
			if A(M)==3:
				N=list(H);S=[0]*3
				for F in C(2,-1,-1):
					T=N[F+2]%D;S[F]=T
					for P in C(3):N[F+P]=(N[F+P]-T*M[P])%D
				break
		Q=[]
		for R in(M,S):
			B=e(R[0]);G=e((2*B-R[1])%D)
			if G is K:B=-B%D;G=e((2*B-R[1])%D)
			Q.append([B,G,1]);Q.append([B,-G%D,1])
		return Q
	W=L;f=h=i=0;o=[]
	for d in P:
		H=[0]*9
		for p in(0,2,4,6,8):H[p]=N(M.F_REC_COEFFS[p],d,E)
		A5=U(H[8],-1,E);H=[A*A5%E for A in H];X=[A%D for A in H];R=I([0,1],D,X,D);R=(R+[0])[:B(2,A(R))];R[1]=(R[1]-1)%D;W&=A(n(R,X,D))==1;A6=[A*X[A]%D for A in C(1,9)];K=[]
		for F in A3(X):r=S(H,F,E);assert q(A%D==0 for A in r);A7=[A//D for A in r];s=S(V(V(A7,[F[1],2],D),I(S(A6,F,D),E-2,F,D),D),F,D);K.append([(F[B]+D*(s[B]if B<A(s)else 0))%E for B in C(3)])
		j=[1]
		for F in K:j=V(j,F,E)
		W&=A(K)==4 and j==H;f+=A(K);o.append((H,K))
	A8,A9=o[0];T=[O.randrange(1,1<<40),O.randrange(1,1<<40)];Z=[O.randrange(1,1<<40),O.randrange(1,1<<40)];k=I(T,E-1,A8,E);W&=k[0]%D==1 and q(A%D==0 for A in k[1:])
	for F in A9:a=I(T,E-1,F,E);l=I(Z,E-1,F,E);m=I(S(V(T,Z,E),F,E),E-1,F,E);i+=a!=S(k,F,E);t=[(a[0]-1)//D,(a[1]if A(a)>1 else 0)//D];u=[(l[0]-1)//D,(l[1]if A(l)>1 else 0)//D];v=[(m[0]-1)//D,(m[1]if A(m)>1 else 0)//D];h+=(t[0]+u[0])%D!=v[0]or(t[1]+u[1])%D!=v[1]
	Q=((M.U_BN254+1)*N(M.W_COEFFS,P[0],E)+2)%E;G=M._roots_mod([Q%D,0,1],D)[0];J=(G-(G*G+Q)*U(2*G%D,-1,D))%E;w=(T[0]+T[1]*J)%E;x=(Z[0]+Z[1]*J)%E;y=U(w,D-1,E);z=U(x,D-1,E);AA=U(w*x%E,D-1,E);b&=y%D==1 and z%D==1 and((y-1)//D+(z-1)//D)%D==(AA-1)//D;return Y(ok=bool(A2 and b and W and c==12 and f==24 and i==0 and h==0),h_roots_r2=A(P),g_linear_factors_r2=c,f_quad_factors_r2=f,eps_f_bits=(E-1).bit_length(),eps_g_bits=(D-1).bit_length(),r2_limbs=8,iso_errs=i,hom_errs=h)
def _et_verify(M,E,seed=20261123):
	Z='ex_g_bits';a='trunc_g_bits';b='ex_f_bits';c='trunc_f_bits';import random as A4;from fractions import Fraction as S;H=(1,473,344,58,71,434),(1,642,473,17,681,58),(1,344,642,434,199,17)
	if M._OHM_CACHE is None:M.is_ideal_primitive_oh([1,0,0,0,0,0],[0,1,0,0,0,0])
	A5=M._OHM_CACHE;d=V(1 for A in H for B in O(6)for C in O(6)if A[B]*A[C]%729!=V(A5[B][C][D]*A[D]for D in O(6))%729);e=len({tuple(A%3 for A in A)for A in H})==3;A6=[[S(A,3)for A in A]for A in M.ZK_NUM];A=[A6[A][:]+[S(1 if A==B else 0)for B in O(6)]for A in O(6)]
	for B in O(6):
		f=next(C for C in O(B,6)if A[C][B]!=0);A[B],A[f]=A[f],A[B];A7=A[B][B];A[B]=[A/A7 for A in A[B]]
		for I in O(6):
			if I!=B and A[I][B]:A8=A[I][B];A[I]=[A[I][C]-A8*A[B][C]for C in O(12)]
	A9=[A[6:]for A in A]
	def g(p):A=[V(S(p[A])*A9[A][B]for A in O(6))for B in O(6)];assert q(A.denominator==1 for A in A);return[A.numerator for A in A]
	AA={A:g(M.F_REC_COEFFS[A])for A in(8,6,4,2,0)};AB=g(M.G_LEAD_COEFFS);h=V(1 for A in H if[V(AA[C][B]*A[B]for B in O(6))%729 for C in(8,6,4,2,0)]!=[1,374,615,650,286]or[V(AB[B]*A[B]for B in O(6))%729,A[0]%729]!=[68,1]);i=A4.Random(seed);j=lambda x:6 if x%729==0 else next(A for A in O(6)if x//3**A%3!=0);T=W=0
	while W<1500:
		AC=[i.randrange(729)for A in O(6)];AD=[i.randrange(729)for A in O(6)];k=[V(AC[A]*B[A]for A in O(6))%729 for B in H];l=[V(AD[A]*B[A]for A in O(6))%729 for B in H]
		if any(k[A]%3==0 and l[A]%3==0 for A in O(3)):continue
		W+=1
		for m in O(3):
			N,P=k[m],l[m];F,G=N*N%729,P*P%729;n=j((U(F,4,729)+374*U(F,3,729)*G+615*F*F*G*G+650*F*U(G,3,729)+286*U(G,4,729))%729);o=j((68*F+G)%729)
			if(N%3==0 or P%3==0)and(n!=0 or o!=0)or N%3 and P%3 and(n!=2 or o<1):T+=1
	p=[(C,B)for B in O(7)for C in O(7)if not any((A*A+B*A+C)%7==0 for A in O(7))and(lambda z:[z.__setitem__(A-1,(z[A-1]-z[A]*B)%7)or z.__setitem__(A-2,(z[A-2]-z[A]*C)%7)for A in O(6,1,-1)]and z[0]%7==0 and z[1]%7==0)([3,3,0,2,1,5,1])];r=M.U_BN254%7;X=len(p)==3
	for(AE,AF)in p:
		C=lambda x,y:((x[0]*y[0]-x[1]*y[1]*AE)%7,(x[0]*y[1]+x[1]*y[0]-x[1]*y[1]*AF)%7);J=lambda x,y:((x[0]+y[0])%7,(x[1]+y[1])%7);Q=C((0,1),(0,1));Y=C(Q,Q);s=C(Y,(0,1));D=(-s[0]+Y[0]-Q[0])%7,(-s[1]+Y[1]-Q[1]-2)%7;AG=(8+5*D[0])%7,5*D[1]%7;AH=(30+6*D[0])%7,6*D[1]%7;AI=(-4-7*D[0])%7,-7*D[1]%7;AJ=(-5-2*D[0])%7,-2*D[1]%7;AK=((r+1)*D[0]+2)%7,(r+1)*D[1]%7;u=v=w=0
		for x in O(7):
			for y in O(7):K=C((x,y),(x,y));R=C(K,K);z=J(C(R,R),J(C(AG,C(R,K)),J(C(AH,R),J(C(AI,K),AJ))));A0=J(AK,K);u+=z==(0,0);v+=A0==(0,0);w+=z==(0,0)==A0
		X=X and u==4 and v==2 and w==0
	L=(-13**5+13**4-13**2-26)%19;AL=[(-5-2*L)%19,0,(-4-7*L)%19,0,(30+6*L)%19,0,(8+5*L)%19,0,1];A2=[A for A in O(19)if V(AL[B]*U(A,B,19)for B in O(9))%19==0];A3=[A for A in O(19)if((M.U_BN254%19+1)*L+2+A*A)%19==0];AM=[A for A in O(19)if(A**6-2*A**5+A**4+2*A**3-4*A+3)%19==0]==[13]and len(A2)==4 and len(A3)==2 and not t(A2)&t(A3);return dict(ok=d==0 and e and h==0 and T==0 and X and AM and E[c]<=E[b]+1e-12 and E[a]<=E[Z]+1e-12,hom_errs=d,distinct_3_primes_ok=e,coeff_mod729_errs=h,law_errs=T,tested=W,n_classes=E['n_classes'],ex_f_bits=A1(E[b],5),ex_g_bits=A1(E[Z],5),trunc_f_bits=A1(E[c],5),trunc_g_bits=A1(E[a],5))