_A='rows';Au=RuntimeError;Ag=list;Af=round;A6=enumerate;t=float;q=min;W=int;O=sum;I=len;D=range;B5='pool_quad';B6=B5;A2=.0;y=1.;V=False;Ce=B6;Q=A2;J=None;U=y;AI=V;AJ=True;B7='sensitivity';B8='boot_dp_surv_margin';B9='f_node_log2';BB='boot_x_ea';BC='boot_root_retained_bytes_log2';BD='mem_1own_log2';BE='b2_build_1p_ram_log2';BA='b2_1p_ram_log2';BF='score_1node_ram_log2';BG='emit_1own_ram_log2';BH='list_1node_ram_log2';BI='fail_terms';BJ='ram_log2';AV='success';BK='succ_exact';B2='merge_backsub_errors';A7='k5_exp';B0='N_sw_U';BL='n_nonprim_in';BM='n_prim_in';BN='diagnostics';BO='boot_mini';An='ht_run';BP='zero_float_geom';BQ='all_off';CB='descbk';CC='lat_lll';BR='lat_b2';CD='phi_dag_one';BS='declared.json';B='files';AW='checks';Ao='boot_root_bytes_log2';Ap='score_numerator';CE='post_merge_cols_lost';BT='filtsim_cur20';A8='plan59';AX=D;AY="kernel-emulation and boot-replay checks; not in the default run because of the board's per-run time limit";A9='K_gate';AZ='boot_dp';A1='kernels_v32.s';Aa='two_logs';Ab=bool;Aq='u18';AF='kernels';AG=SystemExit;A3='not_run';A0='all_on';z=t;AA=max;s='part';r=abs;A4=y;n='claim';m=_A;Ac=None;d='stor_bound';c='claim_exact';b=all;a=str;o='per_cell';T=print;S='exp_run';R=True;P='la';N=W;G='descent';F='geometry';E=dict;H='ok';C=Af;import json as j,math as l,sys,time;from pathlib import Path;A=Path(__file__).resolve().parent;i=A/B if(A/B/BS).is_file()else A
if a(i)not in sys.path:sys.path.insert(0,a(i))
import model_bn254_v6 as M,verify_bn254_v6 as k,descent_bn254_v6 as DESC,hx_z6 as BU,c6_adaptive as AH,v20_lat_b2 as Z,v25_verify as Ar,boot_dp as AB,boot_mini as Ad,v32_verify as A5,pt_verify as BV,fd_bounds as Ae,os
def CF(kpath):
	B2='delta_b1_copy';u='8';v=',';f=kpath;import random as Be,re,math as A5;from fractions import Fraction as P;import stor_bound as B3;K=(1<<64)-1;Bf=1<<63;Bg=B3.ko(f).read();Cm=Bg.splitlines()
	def i(path,seg):
		H=seg;Z=Cm;K=[];L=AI;M={};C=J;D=J
		for A in Z:
			B=A.split('//',1)[0].strip()
			if A.strip().startswith('//@seg '):S=A.strip().split()[1];L=S in H if isinstance(H,(tuple,Ag,set))else S==H;continue
			if A.strip().startswith('//@end'):L=AI;continue
			if not L or not B or B.startswith('.arch'):continue
			if B.startswith('.macro '):N=B[7:].split(J,1);a=N[0];O=[A.strip()for A in N[1].split(v)]if I(N)>1 else[];C=a,O,[];continue
			if B=='.endm':M[C[0]]=C[1],C[2];C=J;continue
			if C is not J:C[2].append(B);continue
			if B.startswith('.rept '):D=W(B.split()[1]),[];continue
			if B=='.endr':K.extend(D[1]*D[0]);D=J;continue
			T=D[1]if D is not J else K;F=B.split(J,1)
			if F[0]in M:
				O,b=M[F[0]];c=[A.strip()for A in F[1].split(v)]if I(F)>1 else[]
				for d in b:
					P=d
					for(e,f)in zip(O,c):P=P.replace('\\'+e,f)
					T.append(P)
			else:T.append(B)
		Q={};E=[];U={}
		for A in K:
			if A.endswith(':'):
				R=A[:-1]
				if R.isdigit():U.setdefault(R,[]).append(I(E))
				else:Q[R]=I(E)
			else:E.append(A)
		for(V,A)in A6(E):
			for G in('1','2'):
				if A.endswith(' '+G+'f')or A.endswith(v+G+'f'):X=next(A for A in U[G]if A>V);Y=f"__n{G}_{X}";Q[Y]=X;E[V]=A[:-2]+Y
		return E,Q
	B4=3735879680;Cn=re.compile(',(?![^\\[]*\\])').split
	def T(ins,lb,r0,mem,mx=500000,bmem=J,pc0=0,pc_ge=J):
		w='add';l='eq';m='lo';n='hs';o='wzr';p='xzr';q=pc_ge;j='w';f=lb;X='[]';R=mem;M='#';E=[0]*32;E[30]=B4
		for(Z,A4)in r0.items():E[Z]=A4&K
		V=g=O=A8=0;Q=pc0;r=0;x=0;A5=I(ins);y=[]
		for k in ins:C,z=(k.split(J,1)+[''])[:2];y.append((C,[A.strip()for A in Cn(z)]if z else[],k))
		def G(t):return 31 if t in(p,o)else W(t[1:])
		def F(t):
			if t in(p,o):return 0
			A=E[W(t[1:])];return A&4294967295 if t[0]==j else A
		def P(t,v0):
			if t in(p,o):return
			E[W(t[1:])]=v0&4294967295 if t[0]==j else v0&K
		def N(t):return W(t.lstrip(M),0)
		while Q<A5:
			r+=1
			if q is not J and Q>=q:x+=1
			if r>mx:raise Au('emu timeout')
			C,A,k=y[Q];Q+=1
			if C=='ret':
				A0=E[30]if not A else E[G(A[0])]
				if A0==B4:break
				Q=A0;continue
			if C=='mov':P(A[0],N(A[1])if A[1].startswith(M)else F(A[1]))
			elif C=='ld64b':
				S=G(A[0]);h=G(A[1].strip(X));H=E[h];assert H%64==0 and S%2==0 and S<=22 and not S<=h<S+8
				for Z in D(8):E[S+Z]=R.get(H+8*Z,0)
			elif C=='st64b':
				S=G(A[0]);h=G(A[1].strip(X));H=E[h];assert H%64==0 and S%2==0 and S<=22 and not S<=h<S+8
				for Z in D(8):R[H+8*Z]=E[S+Z]
			elif C=='ldr':
				a=I(A)==3 and A[2].startswith(M);b=A[1].strip(X);B=[A.strip()for A in b.split(v)]
				if I(B)==1:H=E[G(B[0])]
				elif I(B)==2:H=E[G(B[0])]+(N(B[1])if B[1].startswith(M)else E[G(B[1])])&K
				else:s=W(B[2].split(M)[1]);H=E[G(B[0])]+(E[G(B[1])]<<s)&K
				P(A[0],R.get(H,0))
				if a:E[G(B[0])]=E[G(B[0])]+N(A[2])&K
			elif C=='str':
				a=I(A)==3 and A[2].startswith(M);b=A[1].strip(X);B=[A.strip()for A in b.split(v)]
				if I(B)==1:H=E[G(B[0])]
				elif I(B)==2:H=E[G(B[0])]+(N(B[1])if B[1].startswith(M)else E[G(B[1])])&K
				else:s=W(B[2].split(M)[1]);H=E[G(B[0])]+(E[G(B[1])]<<s)&K
				R[H]=F(A[0])
				if a:E[G(B[0])]=E[G(B[0])]+N(A[2])&K
			elif C=='ldp':
				a=I(A)==4 and A[3].startswith(M);b=A[2].strip(X);B=[A.strip()for A in b.split(v)];H=E[G(B[0])]+(N(B[1])if I(B)>1 else 0)&K;P(A[0],R.get(H,0));P(A[1],R.get(H+8,0))
				if a:E[G(B[0])]=E[G(B[0])]+N(A[3])&K
			elif C=='stp':
				a=I(A)==4 and A[3].startswith(M);b=A[2].strip(X);B=[A.strip()for A in b.split(v)];H=E[G(B[0])]+(N(B[1])if I(B)>1 else 0)&K;R[H]=F(A[0]);R[H+8]=F(A[1])
				if a:E[G(B[0])]=E[G(B[0])]+N(A[3])&K
			elif C=='ldadd':H=E[G(A[2].strip(X))];A1=R.get(H,0);R[H]=A1+F(A[0])&K;P(A[1],A1)
			elif C=='bfi':A2=N(A[2]);A6=N(A[3]);A3=(1<<A6)-1;P(A[0],F(A[0])&~(A3<<A2)|(F(A[1])&A3)<<A2)
			elif C=='blr':E[30]=Q;Q=E[G(A[0])]
			elif C in(w,'adds','sub','subs','adc','adcs','sbc','sbcs'):
				i=A[0][0]==j;c=4294967295 if i else K;t=1<<31 if i else Bf;T=F(A[1]);L=N(A[2])if A[2].startswith(M)else F(A[2])
				if I(A)==4 and A[3].startswith('lsl'):L=L<<W(A[3].split(M)[1])&c
				if C.startswith(w):U=T+L;O=1 if U>c else 0
				elif C.startswith('adc'):U=T+L+O;O=1 if U>c else 0
				elif C.startswith('sub'):U=T-L;O=1 if T>=L else 0
				else:U=T-L-(1-O);O=1 if T>=L+(1-O)else 0
				d=U&c
				if C.endswith('s'):V=1 if d==0 else 0;g=1 if d>=t else 0
				P(A[0],d)
			elif C in('cmp','cmn'):
				i=A[0][0]==j;c=4294967295 if i else K;t=1<<31 if i else Bf;T=F(A[0]);L=N(A[1])if A[1].startswith(M)else F(A[1])
				if C=='cmp':U=T-L;O=1 if T>=L else 0
				else:U=T+L;O=1 if U>c else 0
				d=U&c;V=1 if d==0 else 0;g=1 if d>=t else 0
			elif C=='csel':Y=A[3];u=O==1 if Y==n else O==0 if Y==m else V==1 if Y==l else g==1 if Y=='mi'else V==0;P(A[0],F(A[1])if u else F(A[2]))
			elif C=='and':L=~W(A[2][2:],0)&K if A[2].startswith('#~')else N(A[2])if A[2].startswith(M)else F(A[2]);P(A[0],F(A[1])&L)
			elif C=='orr':
				L=N(A[2])if A[2].startswith(M)else F(A[2])
				if I(A)==4 and A[3].startswith('lsl'):L=L<<W(A[3].split(M)[1])&K
				P(A[0],F(A[1])|L)
			elif C=='eor':P(A[0],F(A[1])^F(A[2]))
			elif C=='lsr':A7=(N(A[2])if A[2].startswith(M)else F(A[2]))&63;P(A[0],F(A[1])>>A7)
			elif C=='staddb':H=E[G(A[1].strip(X))];bmem[H]=bmem.get(H,0)+F(A[0])&255
			elif C=='mul':P(A[0],F(A[1])*F(A[2])&K)
			elif C=='umulh':P(A[0],F(A[1])*F(A[2])>>64)
			elif C=='msub':P(A[0],F(A[3])-F(A[1])*F(A[2])&K)
			elif C=='b':Q=f[A[0]]
			elif C=='cbz':
				if F(A[0])==0:Q=f[A[1]]
			elif C=='cbnz':
				if F(A[0])!=0:Q=f[A[1]]
			elif C=='tbnz':
				if F(A[0])>>N(A[1])&1:Q=f[A[2]]
			elif C=='cset':Y=A[1];P(A[0],1 if(O==1 if Y==n else O==0 if Y==m else V==1 if Y==l else V==0)else 0)
			elif C.startswith('b.'):
				e=C[2:];u=O==0 if e==m else O==1 if e==n else O==1 and V==0 if e=='hi'else V==1 if e==l else V==0 if e=='ne'else g==1 if e=='mi'else g==0
				if u:Q=f[A[0]]
			else:raise Au(f"unhandled op {k}")
		return E,R,x if q is not J else r
	w=Be.Random(20261129);R=0;S=1009;Bh=373;Ae=17;Y=256;Bi,Bj=i(f,'list_p1');Co,Cp=i(f,'list_b1_p2');j,k,Bk,Cq=(1<<63)-8*S,131072,196608,1048576;L={};Z,L,Cr=T(Bi,Bj,{7:j+8*Ae,12:8*S,13:k,14:k+8*Y,20:8*Bh,22:1},L);B5=[];B6={};AO=Ae
	for A in D(Y):AO=(AO+Bh)%S;B5.append(AO);B6[AO]=B6.get(AO,0)+1
	for A in D(Y):R+=L.get(k+8*A)!=j+8*B5[A]
	for(g,Cs)in B6.items():R+=L.get(j+8*g)!=Cs
	Ah=[w.randrange(1,1<<52)for A in D(Y)];Ah[0]=(1<<49)-1;Ah[1]=(1<<52)-1
	for(A,x)in A6(Ah):L[Bk+8*A]=x
	B7=Cq;Bl={}
	for g in D(S):Ct=L.get(j+8*g,0);Bl[g]=B7;L[j+8*g]=B7;B7+=8*Ct
	Z,L,Cu=T(Co,Cp,{19:k,20:Bk,21:k+8*Y,22:8},L);Ai={}
	for(g,A7)in zip(B5,Ah):Ai.setdefault(g,[]).append(A7)
	for(g,Bm)in Ai.items():R+=[L.get(Bl[g]+8*A)for A in D(I(Bm))]!=Bm
	Cv={};Bn=AJ;Bo=Q;Cw,Cx=i(f,'bcast_ls64');Aj,Bp=6291456,7340032
	for A in D(128):L[Aj+8*A]=w.randrange(1<<64)
	Z,L,Cy=T(Cw,Cx,{19:Aj,20:Bp,21:Aj+1024},L)
	for A in D(128):R+=L.get(Bp+8*A)!=L.get(Aj+8*A)
	B8,AP=i(f,('b1_row_sec',B2));B9=AP[B2];AQ=AP['seg_b1_row_sec'];y,AR,AS=8388608,9437184,10485760;A8=32;z={};BA=[]
	for A in D(A8):
		A0=A*1024;AT=w.randrange(1,4)*256;Cz=A0+AT;z[y+16*A]=A0;z[y+16*A+8]=Cz
		for BB in D(0,AT,8):AU=w.randrange(1<<64);z[AR+A0+BB]=AU;BA.append(AU)
	Bq,z,Br=T(B8,AP,{19:y,24:AR,21:A8,22:B9,25:AS},z,pc0=AQ,pc_ge=AQ);C_=[z.get(AS+8*A)for A in D(I(BA))];Bs=AJ
	for D0 in('b1_sync_apply','b1_apply',B2):Ak=re.search(f"//@seg {D0}\\n(.*?)//@end",Bg,re.S);D1={W(A)for A in re.findall('\\b[xw](\\d+)\\b',Ak.group(1))};Bs&=D1.isdisjoint({19,21,22,23,24})
	D2=['ret'if A=='ret x23'else A for A in B8];Bt=AI
	try:T(D2,AP,{19:y,24:AR,21:A8,22:B9,25:AS},dict(z),mx=20000,pc0=AQ)
	except Au:Bt=AJ
	A9={};BC=[]
	for A in D(19):
		A0=A*1024;AT=256;A9[y+16*A]=A0;A9[y+16*A+8]=A0+AT
		for BB in D(0,AT,8):AU=w.randrange(1<<64);A9[AR+A0+BB]=AU;BC.append(AU)
	D3,A9,_=T(B8,AP,{19:y,24:AR,21:19,22:B9,25:AS},A9,pc0=AQ,pc_ge=AQ);Bu=C_==BA and[A9.get(AS+8*A)for A in D(I(BC))]==BC and Bq[21]==0 and D3[21]==0 and Bq[23]==B4 and Br<=4*A8+2*(A8//16)+7 and Bs and Bt;R+=not Bu;Bv=(Br-6)/A8;Bw,D4=i(f,'inv64_odd');BD=0;BE=0
	for BF in[1,3,5,7,(1<<64)-1]+[w.randrange(1<<64)|1 for A in D(32)]:
		Bx,Z,D5=T(Bw,D4,{0:BF},{});BD+=(BF*Bx[1]&K!=1)+(D5!=21)
		if BF==3:BE=Bx[1]
	R+=BD+(BE!=0xaaaaaaaaaaaaaaab);D6,D7=i(f,'r4_s0');D8,D9=i(f,'r2_s0_x2');AA=0
	for F in M.NTT3_PRIMES+M.NTT2_52_PRIMES:
		AV=2
		while pow(AV,(F-1)//2,F)==1 or(F-1)%3==0 and pow(AV,(F-1)//3,F)==1 or(F-1)%5==0 and pow(AV,(F-1)//5,F)==1:AV+=1
		Al=pow(AV,(F-1)//4,F);DA=(Al<<64)//F;l=5242880;Am={};m=[[2*F-1 if A>>B&1 else 0 for B in D(4)]for A in D(16)]+[[w.randrange(2*F)for A in D(4)]for A in D(16)]
		for(A1,B)in A6(m):
			for A in D(4):Am[l+32*A1+8*A]=B[A]
		Z,Am,DB=T(D6,D7,{0:l,19:F,20:2*F,22:Al,23:DA,24:l+32*I(m)},Am);AA+=DB!=27*I(m)
		for(A1,B)in A6(m):AW=[Am[l+32*A1+8*A]for A in D(4)];BG=[(B[0]+B[2]+B[1]+B[3])%F,(B[0]-B[2]+Al*(B[1]-B[3]))%F,(B[0]+B[2]-B[1]-B[3])%F,(B[0]-B[2]-Al*(B[1]-B[3]))%F];AA+=max(AW)>=4*F or[A%F for A in AW]!=BG
		An={}
		for(A1,B)in A6(m):
			for A in D(4):An[l+32*A1+8*A]=B[A]
		Z,An,DC=T(D8,D9,{0:l,20:2*F,24:l+32*I(m)},An);AA+=DC!=12*I(m)
		for(A1,B)in A6(m):AW=[An[l+32*A1+8*A]for A in D(4)];BG=[(B[0]+B[1])%F,(B[0]-B[1])%F,(B[2]+B[3])%F,(B[2]-B[3])%F];AA+=max(AW)>=4*F or[A%F for A in AW]!=BG
	R+=AA;BH,DD=i(f,'emit9_step1');R+=I(BH)!=6;BI,BJ,By,DE=1048576,2097152,4194304,1<<48;A2={}
	for AB in D(5):A2[BI+8*AB]=By+AB*65536+64
	DF=[11,22,0,44,55]
	for A in D(5):A2[BJ+8*A]=DE+DF[A]
	BK={1:8,2:BI,5:BJ,26:8,27:8};Bz={A:[]for A in D(5)}
	for A in D(5):DG=A2[BJ+8*A];Bz[A].append(DG);BK,A2,DH=T(BH,DD,{1:8,2:BK[2],5:BK[5],26:8,27:8},A2);R+=DH!=6
	for AB in D(5):B_=By+AB*65536+64;DI=(A2[BI+8*AB]-B_)//8;R+=[A2[B_+8*A]for A in D(DI)]!=Bz[AB]
	C0=M.load_data();Ao=C0['t4_geom'];Ap=Ao['EMB_ZK'];Aq=[]
	for DJ in Ao['UMATS']:x=[DJ[A][0]for A in D(6)];Aq.append([O(x[B]*Ap[A][B][0]for B in D(6))**2+O(x[B]*Ap[A][B][1]for B in D(6))**2 for A in D(3)])
	n=[[P(A).limit_denominator(10**9)-1 for A in A]for A in Aq];N=[[t(A)for A in A]for A in n]
	def AC(P0,g0):
		B=P0
		if not B:return[]
		G=I(B);E=[g0[0]*A[0]+g0[1]*A[1]+g0[2]*A[2]for A in B]
		if not any(A>0 for A in E):return[]
		if all(A>=0 for A in E):return B
		H=[]
		for F in D(G):
			A,J,C,K=B[F],B[(F+1)%G],E[F],E[(F+1)%G]
			if C>=0:H.append(A)
			if(C<0)!=(K<0)and C and K:L=C/(C-K);H.append((A[0]+L*(J[0]-A[0]),A[1]+L*(J[1]-A[1]),A[2]+L*(J[2]-A[2])))
		return H
	def BL(P0):A=P0;return abs(O(A[B][0]*A[B-1][1]-A[B-1][0]*A[B][1]for B in D(I(A))))if I(A)>2 else P(0)
	BM=[(P(1),P(0),P(0)),(P(0),P(1),P(0)),(P(0),P(0),P(1))]
	def Ar(ui,sh):B=[Aq[ui][(A-sh)%3]for A in(0,1,2)];return q(D(6),key=lambda vi:max(abs(Aq[vi][A]-B[A])for A in(0,1,2)))
	def C1(cuts):
		E=cuts;O=[(J,E[0])]+[(E[A],E[A+1])for A in D(I(E)-1)]+[(E[-1],J)];Q=[];R=P(0)
		for A in D(3):
			U,V=(A+1)%3,(A+2)%3;L=[0,0,0];L[A]=1;L[U]=-1;M=[0,0,0];M[A]=1;M[V]=-1;W=AC(AC(BM,L),M);S,T=Ar(3,A),Ar(5,A)
			for(F,G)in O:
				B=W
				if F is not J:B=AC(B,[n[S][A]-F for A in(0,1,2)])
				if G is not J:B=AC(B,[G-n[S][A]for A in(0,1,2)])
				if I(B)<3:continue
				for(H,K)in O:
					C=B
					if H is not J:C=AC(C,[n[T][A]-H for A in(0,1,2)])
					if K is not J:C=AC(C,[K-n[T][A]for A in(0,1,2)])
					N=BL(C)
					if N>0:R+=N;X=[t(max(n[A][0]*B[0]+n[A][1]*B[1]+n[A][2]*B[2]for B in C))+1e-09 for A in D(6)];Q.append((t(N),X,A,t(F)if F is not J else-1e9,t(G)if G is not J else 1e9,t(H)if H is not J else-1e9,t(K)if K is not J else 1e9))
		return Q,R
	DK=[P(A,100)for A in(-56,-46,-36,-27,-18,-9,0,12,26,45,70)];DL=[P(-15,100)];BN,C2=C1(DK);BO,C3=C1(DL);BP=I(BN);C4=I(BO);b,G=M.QA_MAX,.455;o,p,DM=G,b-G,G**3;C5=lambda q:q**3/3.-.75*q**4+.6*q**5-q**6/6.;DN=U/(.15**3+3./b**3*(C5(b)-C5(.15)));DO=[(A[0],A[1][0],A[1][1],A[1][2],A[1][3],A[1][4],A[1][5])for A in BN];DP=[(A[0],A[1][0],A[1][1],A[1][2],A[1][3],A[1][4],A[1][5])for A in BO]
	def C6(fs):
		H=[O(1<<A for A in D(6)if B[1+A]>Q)for B in fs];F=[]
		for E in D(64):
			G=[]
			for(C,J)in zip(fs,H):
				if E&~J:continue
				A=sorted([(A,-U/C[1+A])for A in D(6)if E>>A&1],key=lambda x:-x[1]);B=sorted([(A,-U/C[1+A])for A in D(6)if not E>>A&1 and C[1+A]<Q],key=lambda x:x[1]);G.append((C[0],I(A),A[0][0]if A else 0,A[0][1]if A else Q,A[1][0]if I(A)>1 else 0,A[1][1]if I(A)>1 else Q,A[2:]if I(A)>2 else(),I(B),B[0][0]if B else 0,B[0][1]if B else Q,B[1][0]if I(B)>1 else 0,B[1][1]if I(B)>1 else Q,B[2:]if I(B)>2 else()))
			F.append(G)
		return F
	DQ=C6(DO);DR=C6(DP);DS,DT,DU=N[0];DV,DW,DX=N[1];DY,DZ,Da=N[2];Db,Dc,Dd=N[3];De,Df,Dg=N[4];Dh,Di,Dj=N[5];C7=A5.ceil;C8=A5.floor
	def C9(cs,m,qc,bn,i0,d0,i1,d1,sc,_i=W,_F=G,_L=b,_D=DM,_Z=Q,_B=DN):
		D=_F;H=cs;L=M=_Z;N=0
		for(K,S,W,X,Y,Z,T,U,a,b,c,d,V)in bn[m]:
			C=_Z;B=qc
			if S:
				A=H[W]*X
				if A>B:continue
				if A>C:C=A
				if S>1:
					A=H[Y]*Z
					if A>B:continue
					if A>C:C=A
					if T:
						for(O,P)in T:
							A=H[O]*P
							if A>C:C=A
						if C>B:continue
			if U:
				A=H[a]*b
				if A<B:
					B=A
					if C>B:continue
				if U>1:
					A=H[c]*d
					if A<B:
						B=A
						if C>B:continue
					if V:
						for(O,P)in V:
							A=H[O]*P
							if A<B:B=A
						if C>B:continue
			if C<=D:
				if B>=D:E=D
				else:I=B*i0;F=_i(I);E=(F+1 if I>F else F)*d0;E=D if E>D else E
				J=E*E*E;N+=1;L+=K*J
				if sc:Q=_Z if C<=_Z else _i(C*i0)*d0;M+=K*(J-Q*Q*Q)
			if B>D:
				if B>=_L:G=_L
				else:I=(B-D)*i1;F=_i(I);G=D+(F+1 if I>F else F)*d1;G=_L if G>_L else G
				J=G*G*G;N+=1;L+=K*(J-_D)
				if sc:R=D if C<=D else D+_i((C-D)*i1)*d1;M+=K*(J-R*R*R)
		return L*_B,N,M*_B
	As,AD,AX=32,4,4;At=[]
	for CA in D(AD):
		for CB in D(AD):BQ,BR=CA/AD,(CA+1)/AD;BS,BT=CB/AD,(CB+1)/AD;At.append(((BQ,BS),(BR,BS),(BQ,BT)));At.append(((BR,BT),(BR,BS),(BQ,BT)))
	Dk=M.K_RAD_B1A/o;Dl=o/M.K_RAD_B1A;Dm=M.K_RAD_B1A/p;Dn=p/M.K_RAD_B1A;Do=M.K_RAD_B1B/o;Dp=o/M.K_RAD_B1B;Dq=M.K_RAD_B1B/p;Dr=p/M.K_RAD_B1B;Av=As*I(At);CC=[Q]*5;CD=[Q]*5;CE=Be.Random(20261129);Aw=CE.random;Ds=U/As
	for Dt in D(As):
		Du=Dt/As
		for(Dv,CF,CG)in At:
			BU,BV=Dv;Dw,Dx=CF[0]-BU,CF[1]-BV;Dy,Dz=CG[0]-BU,CG[1]-BV;x=[];CH=[];CI=[];CJ=[];CK=[]
			for Z in D(AX):
				V=b*(Du+Ds*Aw())**(U/3.);AY=Aw();AZ=Aw()
				if AY+AZ>U:AY=U-AY;AZ=U-AZ
				c=BU+AY*Dw+AZ*Dy;d=BV+AY*Dx+AZ*Dz
				if c+d>U:c=U-c;d=U-d
				AE=U-c-d;CL=V*(DS*c+DT*d+DU*AE);CM=V*(DV*c+DW*d+DX*AE);CN=V*(DY*c+DZ*d+Da*AE);CO=V*(Db*c+Dc*d+Dd*AE);CP=V*(De*c+Df*d+Dg*AE);CQ=V*(Dh*c+Di*d+Dj*AE);CR=CL,CM,CN,CO,CP,CQ;Ak=(CL<0)|(CM<0)<<1|(CN<0)<<2|(CO<0)<<3|(CP<0)<<4|(CQ<0)<<5;CS=b if U-V>b else U-V;D_,E0,E1=C9(CR,Ak,CS,DQ,Dk,Dl,Dm,Dn,AJ);E2,E3,Z=C9(CR,Ak,CS,DR,Do,Dp,Dq,Dr,AI);x.append(D_);CH.append(E0);CI.append(E1);CJ.append(E2);CK.append(E3)
			for(CT,CU)in A6((x,CH,CI,CJ,CK)):CV=O(CU)/AX;CC[CT]+=CV;CD[CT]+=O((A-CV)**2 for A in CU)/(AX-1)/AX
	AF=[CC[A]/Av for A in D(5)];AG=[A5.sqrt(CD[A])/Av for A in D(5)];e=[AF[A]+3.78*AG[A]for A in D(5)];CW,CX,Z,Z,Z,E4=M.build_exact_int_geom(Ao);Ax=C0[Ce];BW,CY,BX,E5=Ax['wa'],Ax['wb'],Ax['ra0'],Ax['rb0_ga'];Aa=BW*W(Af(BX*BX))*E4;E6=Ao['GA'];A3=[[Q]*6 for A in D(6)]
	for H in D(6):
		for X in D(H+1):CZ=E6[H][X]-O(A3[H][A]*A3[X][A]for A in D(X));A3[H][X]=A5.sqrt(CZ)if H==X else CZ/A3[X][X]
	Ab=[[Q]*6 for A in D(6)]
	for H in D(6):
		Ab[H][H]=U/A3[H][H]
		for X in D(H):Ab[H][X]=-O(A3[H][A]*Ab[A][X]for A in D(X,H))/A3[H][H]
	E7=[[A for A in BN if A[2]==B]for B in D(3)];E8=[[A for A in BO if A[2]==B]for B in D(3)];E9=[(Ar(3,A),Ar(5,A))for A in D(3)];AH=A5.sumprod;Ay=lambda mat,v:v[0]*AH(mat[0],v)+v[1]*AH(mat[1],v)+v[2]*AH(mat[2],v)+v[3]*AH(mat[3],v)+v[4]*AH(mat[4],v)+v[5]*AH(mat[5],v)
	def Ca(v):A=[O(v[B]*Ap[A][B][0]for B in D(6))**2+O(v[B]*Ap[A][B][1]for B in D(6))**2 for A in D(3)];B=A[0]+A[1]+A[2];return A[0]/B,A[1]/B,A[2]/B
	def EA(eb,sc_by_c):
		A=eb;E=0 if A[0]>=A[1]and A[0]>=A[2]else 1 if A[1]>=A[2]else 2;C,D=E9[E];F=N[C][0]*A[0]+N[C][1]*A[1]+N[C][2]*A[2];G=N[D][0]*A[0]+N[D][1]*A[1]+N[D][2]*A[2]
		for B in sc_by_c[E]:
			if B[3]-1e-12<=F<=B[4]+1e-12 and B[5]-1e-12<=G<=B[6]+1e-12:return B[1]
	AK=AL=AM=Az=0;EB=CE.gauss
	while Az<2000:
		BY=[EB(0,1)for A in D(12)];Cb=Aw()**(U/12.)/A5.sqrt(O(A*A for A in BY));A_=[W(Af(O(Ab[B][A]*BY[B]*Cb*BX for B in D(A,6))))for A in D(6)];A7=[W(Af(O(Ab[B][A]*BY[6+B]*Cb*E5 for B in D(A,6))))for A in D(6)]
		if not any(A_)or not any(A7):continue
		BZ=BW*Ay(CW,A_);Ba=CY*Ay(CW,A7)
		if BZ+Ba>Aa or 20*BZ>17*Aa or 20*Ba>17*Aa:continue
		if any(BW*Ay(CX[A],A_)+CY*Ay(CX[A],A7)<0 for A in D(6)):continue
		Az+=1;V=BZ/Aa;Ac=Ba/Aa;Bb=Ca(A_);Ai=Ca(A7);EC=[N[A][0]*Bb[0]+N[A][1]*Bb[1]+N[A][2]*Bb[2]for A in D(6)]
		for(AN,ED,r)in((u,E7,M.K_RAD_B1A),('2',E8,M.K_RAD_B1B)):
			Cc=EA(Ai,ED)
			if Cc is J:
				if AN==u:AK+=1;AM+=1
				else:AL+=1
				continue
			h=Q;A4=q(b,U-V);Cd=AJ
			for A in D(6):
				Bc=V*EC[A];B0=Cc[A]
				if Bc<Q:
					if B0<=Q:Cd=AI;break
					Cf=-Bc/B0
					if Cf>h:h=Cf
				elif B0<Q:
					Cg=Bc/-B0
					if Cg<A4:A4=Cg
			if not Cd or h>A4:
				if AN==u:AK+=1;AM+=1
				else:AL+=1
				continue
			if Ac<=G:
				Ch=q(G,C7(q(G,A4)*r/o)*(o/r));EE=Q if h<=Q else C8(h*r/o)*(o/r)
				if not(h<=G and Ac<=Ch+1e-12):
					if AN==u:AK+=1
					else:AL+=1
				if AN==u and not(h<=G and EE-1e-12<=Ac<=Ch+1e-12):AM+=1
			else:
				Ci=q(b,G+C7((q(b,A4)-G)*r/p)*(p/r));EF=G if h<=G else G+C8((h-G)*r/p)*(p/r)
				if not(A4>G and Ac<=Ci+1e-12):
					if AN==u:AK+=1
					else:AL+=1
				if AN==u and not(A4>G and EF-1e-12<=Ac<=Ci+1e-12):AM+=1
	s=(Cr-1)/Y
	for Cj in(1,S//8,S//4,S//3,S*2//5,S//2-1,S//2):
		B1={};_,B1,EG=T(Bi,Bj,{7:j+8*Ae,12:8*S,13:k,14:k+8*Y,20:8*Cj,22:1},B1);s=max(s,(EG-1)/Y);Ad=Ae;Bd={}
		for EH in D(Y):Ad=(Ad+Cj)%S;R+=B1.get(k+8*EH)!=j+8*Ad;Bd[Ad]=Bd.get(Ad,0)+1
		for(EI,EJ)in Bd.items():R+=B1.get(j+8*EI)!=EJ
	Ck=(Cu-1)/Y;Cl=(Cy-1)/128.;EK=e[0]<=M.S_B1A_SEC and e[1]<=M.RUNS_B1A_SEC and e[2]<=M.S_SC_SEC and e[3]<=M.S_B1B_SEC and e[4]<=M.RUNS_B1B_SEC;EL=R==0 and Bn and s<=3.28 and s+Ck<=M.C_LIST_B1 and s+M.B2_PREFIX_MULT*Bo<=M.C_LIST_B2 and Cl*2.<=1.035 and Bv<=M.C_B1_ROW_RUN and BP==B3.N_SEC==M.N_SEC_B1A and C4==M.N_SEC_B1B and C2==BL(BM)and C3==BL(BM)and B3.SEC_PAD==1+BP*128 and EK and Az==2000 and AK==0 and AL==0 and AM==0;return E(ok=EL,errs=R,list_p1_ir=C(s,4),list_b1_total_ir=C(s+Ck,4),list_b2_rates=Cv,list_b2_total_ir=C(s+M.B2_PREFIX_MULT*Bo,4),list_b2_e2e_consumer_ok=Bn,bcast_ir_per_16b=C(Cl*2.,5),b1_row_sec_ir=C(Bv,4),b1_row_sec_e2e_ok=Bu,inv64_odd_ops=I(Bw),inv64_odd_x3_hex=hex(BE),inv64_odd_errs=BD,ntt_s0_emu_errs=AA,ebody_ops=I(BH),delta2_12x12_sectors=BP,delta2_2x2_sectors=C4,delta2_areas_exact=[a(C2),a(C3)],mc_samples=Av*AX,mc_strata=Av,mc_z=3.78,mc_s_b1a=E(mean=C(AF[0],5),se=C(AG[0],5),ub=C(e[0],5),cap=M.S_B1A_SEC),mc_runs_b1a=E(mean=C(AF[1],3),se=C(AG[1],3),ub=C(e[1],3),cap=M.RUNS_B1A_SEC),mc_s_sc=E(mean=C(AF[2],5),se=C(AG[2],5),ub=C(e[2],5),cap=M.S_SC_SEC),mc_s_b1b=E(mean=C(AF[3],5),se=C(AG[3],5),ub=C(e[3],5),cap=M.S_B1B_SEC),mc_runs_b1b=E(mean=C(AF[4],3),se=C(AG[4],3),ub=C(e[4],3),cap=M.RUNS_B1B_SEC),jointvor_lattice_pairs=Az,fn_b1a=AK,fn_b1b=AL,fn_sc=AM)
# Certified by filtsim e8 and consumed by filtsim ht; the ledger geometry must match this exact handoff.
E8_LOG2_V_HANDOFF=85.1298165505726
# Conservative u18 bounds certified by filtsim l and consumed by filtsim ledger.
FILTSIM_U18_N_SW_MIN=2e-5
FILTSIM_U18_N_L_MIN=2e-5
FILTSIM_U18_TAB_R_MAX=.8
def main():
	CR='e_runs_per_log';Be='special_q_live';Bd='boot_p6';Bc='live_bareiss_12d_lll';Bb='seed';Ba='log2U';AE='n';Bf='boot_dp_pair_loss';Bg='prod_256orb_strata_ht';Aw='v20_lat_b2_and_srt';Bh='prod_256orb_draws_per_stratum';Bi='frac_reg';Bj='gate_passes';Ax='log2_V';Ay='gate_K';Al='succ_decl';Az='boot_2gate_mono';Bk='boot_dp_surv_exact_nl_se';Bl='boot_dp_surv_exact_nl';Bm='kernels_pt.s';AM='shipped_all_on';CS='p_min';CT='lf';CU='exc';Y=time.time();Bn=sys.stdin.read().strip()if not sys.stdin.isatty()else'';L=j.loads(Bn)if Bn else{};D=L.get(s,'default');K=j.loads((i/BS).read_text());J=K['track']
	if D=='filtsim':
		Am=N(L.get(Ba,17));A_=N(L.get(Bb,945));which=L.get('which','z')
		if which=='z':
			B1=k.verify_live_filtsim_z6(log2U=q(AA(Am,10),19),seed=A_,W_target=19,check_kernel=Am<=17,texc_abs=L.get('texc'));W=B1[H];T(j.dumps(E(track=J,part=D,which=which,checks_ok=W,all_ok=W,checks=E(live_filtsim_z6_ok=W),live_filtsim_z6=B1,elapsed_s=C(time.time()-Y,3))));return
		if which=='l':
			w=k.verify_live_filtsim_ladder(seed=945);p=E(live_filtsim_z6_and_wmid_ok=w[H]and w['dim_monotonic_17_to_18']and w['w_mid_monotone_to_zero_ok']and w['w_mid_prod_per_side_zero'],filtsim_u18_handoff_ok=w['u18']['N_sw_U']>=FILTSIM_U18_N_SW_MIN and w['u18']['N_l_U']>=FILTSIM_U18_N_L_MIN and w['u18']['tab_r']<=FILTSIM_U18_TAB_R_MAX);e=E(filtsim_ladder=w)
		elif which=='ledger':
			A=M.compute_ledger(track=J,use_db=R,c_tail_z6=364.);Ck=A[P]['ladder_all4_monotonic']and A[P]['all_runs_28_below_4caps']and A[P]['filtsim_cur28'][AE]>=4 and FILTSIM_U18_N_SW_MIN>A[P][BT][B0]and FILTSIM_U18_N_L_MIN>A[P][BT]['N_l_U']and FILTSIM_U18_TAB_R_MAX<M.TAB_R_CAP;p=E(filtsim_8scale_ladder_ok=Ck);e=E(ledger_handoff=E(N_sw_U_min=FILTSIM_U18_N_SW_MIN,N_l_U_min=FILTSIM_U18_N_L_MIN,tab_r_max=FILTSIM_U18_TAB_R_MAX))
		elif which=='h3':
			x=AH.verify_h3_scaling_and_nu_h();p=E(h3_scaling_and_nu_h_ok=x[H]and x['fixed_instance_deterministic_h3']and x['zero_loss_filtsim_ok']and x['all4_monotone_20_27']and x['hist_v4_exact_ok']and x['fg_dens_ok']and x['u_ram_all_lt_2p30']);e=E(h3_scaling_and_nu_h=x)
		elif which=='rel':
			Au=k.verify_live_genuine_c6_relation_filter(seed=20261120);p=E(live_genuine_c6_rel_filter_ok=Au[H]and Au[CE]==0 and Au[B2]==0);e=E(live_genuine_c6_rel_filter=Au)
		elif which=='hnf':
			C0=k.verify_live_c6_pool_hnf_subsample(n_tot=1000,seed=20261121);p=E(live_pool_hnf_subsample_ok=C0[H]);e=E(live_pool_hnf_subsample=C0)
		elif which=='ht':
			Z.HT_SEED_BASE=N(L.get(An,0))or 5;t=Z.verify_ht_256orb(k_live=4);C2=Ar.verify_ht_pool(t);g=E8_LOG2_V_HANDOFF;e8=Z.E8_LOG2_V_LO<=g-.05 and g-l.log2(M.load_data()[B5][Bi])>Z.E8_LOG2_V_LO and O(A*(t[Bh]-1.)/(B-1.)*O(B/A for(A,B,C)in C)/t[Bh]for(A,B,C)in t[Bg])<l.log(M.OP['lx2']/M.OP['p_lat']);p=E(lattice_b2_ht256_ok=t[H]and t['prod_256orb_exact_rejection_ht']and t['prod_256orb_uniform_random_root_choice']and t['prod_256orb_count']in(128,256)and t['prod_256orb_pt_fallback_orbits']==0,ht_pool_replay_and_pooled_bound_ok=C2[H],e8_denom_le_current_pop_ok=e8);e=E(ht_256orb=t,ht_pool=C2,log2_V_handoff=g)
		elif which=='e8':
			A=M.compute_ledger(track=J,use_db=R,c_tail_z6=364.);g=A[F][Ax];geom=abs(g-E8_LOG2_V_HANDOFF)<=1e-9;static=Z.E8_LOG2_V_LO<=g-.05 and g-l.log2(M.load_data()[B5][Bi])>Z.E8_LOG2_V_LO;p=E(e8_log2_v_handoff_ok=geom,e8_static_bounds_ok=static);e=E(log2_V=g,e8_handoff=E8_LOG2_V_HANDOFF)
		else:raise AG(2)
		W=b(p.values());T(j.dumps(E(track=J,part=D,which=which,checks_ok=W,all_ok=W,checks=p,elapsed_s=C(time.time()-Y,3),**e)))
		if not W:raise AG(1)
		return
	if D=='ablation':
		import stor_bound as CV;from fractions import Fraction as CW
		def CX(sec=1,lst=1,em7=1,pt=1,lla=1,sm_crt=1,pj719=1,canon=1,q2=1,lam4=1,f067=1,bot_sub=1,knap_s4=1,boot_1c=1,boot_3g=1,db6=1,c47=1,tgcsr=1):
			B=[(A,{B:A for(B,A)in A.__dict__.items()if type(A)in(bool,int,float,CW,tuple)})for A in(M,DESC,CV,A5)],dict(M.OP)
			if not sec:M.S_B1A_SEC=y;M.RUNS_B1A_SEC=y;M.S_B1B_SEC=y;M.RUNS_B1B_SEC=y;M.S_SC_SEC=y;M.B1_PREF_COV=1.008
			if not lst:M.C_LIST_B1=24.7;M.C_LIST_B2=40.75
			if not em7:M.C_LAT_EMIT=6.75;M.C_LAT_LEAF=M.C_LAT_EMIT+M.C_LAT_APPLY
			if not c47:M.C_HIT_LO=2.828;M.C_SCAN_G8=201./1024.;M.C_LAT_EMIT=5.821;M.C_LAT_LEAF=M.C_LAT_EMIT+M.C_LAT_APPLY
			if not sm_crt:M.SM_CRT_ON=V
			if not pj719:A5.PJ719_ON=V
			if not canon:M.CANON_EXACT_ON=V
			if not q2:DESC.BOUND_CELL_Q2_ON=V
			if not lam4:M.LA_MONT4_ON=V
			if not f067:M.F0_67_ON=V;M.C_SCAN_ZERO=.4
			if not bot_sub:DESC.BOT_SUBBINS_ON=V
			if not knap_s4:DESC.BOOT_KNAP_S4_ON=V
			if not boot_1c:DESC.BOOT_1CAND_CAP_ON=V
			if not boot_3g:DESC.BOOT_3GATE_ON=V
			if not db6:DESC.DESC_B1_6D6D_ON=V
			if not tgcsr:M.TG_CSR_ON=V;M.K5_CAP=11.5
			M.PT_ON=Ab(pt);M.LLA_ON=Ab(lla);M._DESC_CACHE.clear();M.Am.clear()
			try:A=M.compute_ledger(track=J,use_db=R,c_tail_z6=364.)
			finally:[A.__dict__.update(B)for(A,B)in B[0]];M.OP.update(B[1]);M._DESC_CACHE.clear();M.Am.clear()
			return E(claim=C(A[c],9),exp_run=C(A[S],9),succ_decl=A[Al],gate_K=A[A9],collection=C(A[m]['collection'],6),lists=C(A[m]['lists'],6),two_logs=C(A[m][Aa],6),lat_b2=C(A[o][BR],6),cof=C(A[o]['cof'],6))
		Q=lambda z:tuple(0 if A in z else 1 for A in AX(18));CY=E(shipped_all_on=Q([]),SECTORS_off=Q([0]),LISTS_LS64_off=Q([1]),EMIT7_off=Q([2]),PT_off=Q([3]),L_LA_off=Q([4]),SM_CRT_off=Q([5]),PJ719_off=Q([6]),CANON_off=Q([7]),BOUND_CELL_Q2_off=Q([8]),LA_MONT4_off=Q([9]),F0_67_off=Q([10]),BOT_SUBBINS_off=Q([11]),KNAP_S4_off=Q([12]),BOOT_1CAND_CAP_off=Q([13]),BOOT_3G_off=Q([14]),DESC_B1_6D6D_off=Q([15]),C47_RPN_off=Q([16]),TG_CSR_off=Q([17]));which=L.get('which',AM)
		if which not in CY:raise AG(2)
		f=CX(*CY[which]);A6=E(state_computed=R,shipped_equals_declared=r(f[n]-z(K[n]))<=2.5e-09 and f[Al]==K[AV]and f[Ay]==K[Ay]if which==AM else R,switch_lowers_the_claim_from_all_on=R if which==AM else z(K[n])<f[n]);T(j.dumps(E(track=J,part=D,which=which,checks_ok=b(A6.values()),all_ok=b(A6.values()),checks=A6,state=f,ablation=E({which:f}),descbk_constants=E(status=A3,how_to_run={s:AF}),elapsed_s=C(time.time()-Y,3))))
		if not b(A6.values()):raise AG(1)
		return
	if D==B7:
		which=L.get('which','plain_dickman_rho')
		if which=='plain_dickman_rho':A=M.compute_ledger(track=J,use_db=V)
		elif which=='conservative_lat_b2_plus10':A=M.compute_ledger(track=J,use_db=R,strict_per_owner=R,swar_probe=1e1)
		elif which=='conservative_srt_030_cap':A=M.compute_ledger(track=J,use_db=R,srt_g_cap=.3)
		elif which=='flat_shared_arena_ref':A=M.compute_ledger(track=J,use_db=R,strict_per_owner=V)
		elif which=='de_bruijn_tighter_cap':A=M.compute_ledger(track=J,use_db=R,cap_scale=.8)
		else:raise AG(2)
		T(j.dumps(E(track=J,part=D,which=which,checks_ok=R,all_ok=R,checks=E(),sensitivity=E({which:E(exp_run=C(A[S],6),claim=C(A[c],6))}),elapsed_s=C(time.time()-Y,3))));return
	if D==CB:
		CZ=E(PAIR=('PAIR_SETUP',),FIXB=('FIX_LLL',),OMEGA=('OMEGA_BITS',),IDEAL=('IDEAL',),SCANZERO=('SCAN','ZERO'),HIT=('SIEVE_HIT',));B4={A:getattr(DESC,A)for A in DESC.DESCBK_TYPED}
		def Ca(off):
			B=DESC.descbk_swap(tuple(off));M._DESC_CACHE.clear()
			try:A=M.compute_ledger(track=J,use_db=R,c_tail_z6=364.)
			finally:DESC.descbk_swap(B);M._DESC_CACHE.clear()
			return E(claim=C(A[c],9),exp_run=C(A[S],9),two_logs=C(A[m][Aa],6),constants_off=Ag(off))
		Bp=L.get('which','all_on')
		if Bp=='all_on':off=()
		elif Bp=='all_off':off=tuple(DESC.DESCBK_TYPED)
		elif Bp.endswith('_off')and Bp[:-4]in CZ:off=CZ[Bp[:-4]]
		else:raise AG(2)
		f=Ca(off);changed=any(DESC.DESCBK_NEW[A]!=DESC.DESCBK_TYPED[A]for A in f['constants_off']);A6=E(shipped_equals_declared=r(f[n]-z(K[n]))<=2.5e-09 if Bp=='all_on'else R,off_state_raises_the_claim=R if Bp=='all_on'or not changed else z(K[n])<f[n],constants_restored_after_the_states=b(getattr(DESC,A)==B4[A]for A in B4));T(j.dumps(E(track=J,part=D,which=Bp,checks_ok=b(A6.values()),all_ok=b(A6.values()),checks=A6,states={Bp:f},typed_values=DESC.DESCBK_TYPED,layer_values=DESC.DESCBK_NEW,constants_in_force=B4,note='One DESCBK state per invocation; run which=all_on/all_off/PAIR_off/FIXB_off/OMEGA_off/IDEAL_off/SCANZERO_off/HIT_off and compare claims.',elapsed_s=C(time.time()-Y,3))))
		if not b(A6.values()):raise AG(1)
		return
	if D=='d1':
		AQ=Ae.verify_desc_b1_6d6d(M,DESC);W=AQ[H];T(j.dumps(E(track=J,part=D,checks_ok=W,all_ok=W,checks=E(desc_b1_6d6d_ok=W),desc_b1_6d6d=AQ,elapsed_s=C(time.time()-Y,3))))
		if not W:raise AG(1)
		return
	if D=='desc_b2':
		import exact_levels as EL;which=L.get('which','core')
		if which not in('core','peak','hi','dense'):raise AG(2)
		B2_fp=EL.verify_descent_b2_fp_dfs(M,DESC,seed=N(L.get(Bb,20261210)),which=which);W=B2_fp[H];T(j.dumps(E(track=J,part=D,which=which,checks_ok=W,all_ok=W,checks=E(descent_b2_fp_dfs_ok=W),descent_b2_fp_dfs=B2_fp,elapsed_s=C(time.time()-Y,3))))
		if not W:raise AG(1)
		return
	if D==AF:
		g=k.verify_swar_sb_u7_and_stageB();I=A5.verify_v32_all(M,a(i/A1),seed=20261123);U=Ar.verify_v25_upgrades(seed=20261122);AN=Ar.verify_dist_handoff(a(i));AO=Ae.verify_ntt55_harvey4p(a(i/Bm));AP=Ae.verify_v70_bound_and_mont4(a(i/Bm));X=k.verify_live_bareiss_12d_lll(seed=20261120);h=DESC.verify_live_mont5_and_suyama12_ecm(seed=20261120);u=DESC.verify_live_z6_la_kernels(seed=20261120);AI=AH.verify_split_crt_norms_and_mp_rt(seed=20261120);AQ=E(status=A3,how_to_run={s:'d1'});C1=k.verify_crt_sm_r2();CK=DESC.verify_descbk_constants(M,a(i/A1),X);Cb=N.from_bytes(os.urandom(2),'big')%4096;Br=AB.replay([Cb]);p=E(live_bareiss_12d_lll_limb_ok=X[H]and X['inductive_sr_inv_ok']and X['input_uniform_wc_proved']and X['pair_setup_p59_proved']and X['lat_b2_p61_proved'],crt_sm_r2_ok=C1[H],descbk_constants_ok=CK[H],swar_sb_u7_pure_int_and_stageB_ok=g[H]and g['det_occ_bound_ok']and g['p14_zero_gcd_gm_ok']and g[BP]and g['flat_array_zero_dict_build']and g['flat_sbu7_exact_ok']and g['zero_sort_exact_ok']and g['exact_slot_cutoff_M_t']and not g['qa_stored_in_record'],v32_upgrades_ok=I[H]and I['adic3_exact'][H]and I['ntt3_split_proto_errs']==0 and I['ctail_lazy_errs']==0 and I['bfi_b2_errs']==0 and I['delta_b1_errs']==0 and I['u16_range_ok']and I['sf_uses_survivor_upper_ok']and I['scan8_u16_errs']==0 and I['b1_delta_ops_ok']and I['boot_df_tree_ok']and I['srt_g_leaf_ok']and I['mul_kar_sb_ok']and I['v37_ntt_ok']and I['v39_emit8_ok']and I['v40_descent_ok']and I['step1_tab_8192_inv_errs']==0 and I['rho_tail_ok']and I['ret2d_per_prime_errs']==0 and I['ret2d_mc_ok']and I['exact_w2d_ok']and I['ls64_kernels_ok'],v25_upgrades_ok=U[H]and U['b1_e2e'][H]and U['lat_apply_e2e'][H]and U['a0_chord_kta_errs']==0 and U['a0_chord_ai_order_errs']==0 and U['cone3_s35_alg_ok']and U['cone3_bijection_errs']==0 and U['fd_rem0_u40_errs']==0 and U['tbnz14_single_slot_errs']==0 and U['sh17_x4_var_ks_errs']==0 and U['b0_floor_div_nest_errs']==0 and U['row_capacity_guard_errs']==0 and U['dummy_sink_disjoint_ok']and U['init_scan8_readonly_errs']==0 and U['v28_wheel_ok'],dist_handoff_ok=AN[H],ntt55_harvey4p_ok=AO[H],v75_bound_q2_and_mont4_ok=AP[H],live_mont5_cios_and_suyama12_ecm_ok=h[H]and h['mont2_32_exact_ok']and h['mont5_32_exact_ok']and h['lehmer32_exact_ok']and h['all_L_5_100_below_budget']and h['ecm_1rung_t2_ok'],live_z6_la_5limb_barrett_ok=u[H]and u['unit4_v4_expand_ok']and u['unit4_8vec_ok']and u['unit4_8vec_u64_idx_43b_ok']and u['unit4_8vec_realistic_ir']<=M.C_UNIT_5,split_crt_norms_and_mp_rt_ok=AI[H]and AI['chained_1pass_b2_errs']==0,boot_dp_random_lattice_replay_ok=Br[H]);W=b(p.values());T(j.dumps(E(track=J,part=D,checks_ok=W,all_ok=W,checks=p,live_bareiss_12d_lll=X,descbk=CK,crt_sm_r2=C1,swar_sb_u7_stageB=g,v32_upgrades=I,v25_upgrades=U,dist_handoff=AN,ntt55_harvey4p=AO,v75_bound_q2_and_mont4=AP,live_mont5_cios_and_suyama12_ecm=h,live_z6_la_kernels=u,split_crt_norms_and_mp_rt=AI,desc_b1_6d6d=AQ,boot_dp_replay=Br,elapsed_s=C(time.time()-Y,3))))
		if not W:raise AG(1)
		return
	if D=='pt':
		which=L.get('which','core');hb=N(L.get(An,0))or 5
		if which in('core','t5','pop','full'):
			phase={'core':'core','t5':'t5','pop':'pop','full':'all'}[which];A7=BV.pt_full(a(i),hb=hb,phases=phase);p=E(pt_full_ok=A7[H]);e=E(pt=A7,phase=which)
			if which!='full':
				if which!='t5':e['pt_t5']=E(ok=False,status='not_run',how_to_run={'part':'pt','which':'t5'})
				if which!='pop':e['pt_pop']=E(ok=False,status='not_run',how_to_run={'part':'pt','which':'pop'})
		elif which=='light':
			light=BV.pt_light(a(i));p=E(pt_light_ok=light[H]);e=E(pt_light=light)
		elif which=='all':
			A7=BV.pt_full(a(i),hb=hb);light=BV.pt_light(a(i));p=E(pt_full_ok=A7[H],pt_light_ok=light[H]);e=E(pt=A7,pt_light=light)
		else:raise AG(2)
		W=b(p.values());T(j.dumps(E(track=J,part=D,which=which,checks_ok=W,all_ok=W,checks=p,elapsed_s=C(time.time()-Y,3),**e)))
		if not W:raise AG(1)
		return
	if D=='dag_survivors':DESC.DAG_SURV_X=2.;As=M.compute_ledger(track=J,use_db=R,c_tail_z6=364.);T(j.dumps(E(track=J,part=D,checks_ok=R,dag_survivor_envelope_x2=E(claim=C(As[c],6),exp_run=C(As[S],6),two_dag=C(As[G]['two_dag'],4),two_logs=C(As[G]['two_log'],4)),elapsed_s=C(time.time()-Y,3))));return
	if D==AZ:
		AR=N(L.get('u',-3));Bt=4096;AS=q(AA(N(L.get('j0',0)),0),Bt-1);At=q(AA(N(L.get(AE,4)),1),8,Bt-AS);A7=AB.replay(Ag(AX(AS,AS+At)),full=R);AT=AB.prod_s20_audit(AX(2))if AS==0 else E(status=A3,how_to_run={s:AZ,'j0':0});ck=E(boot_dp_replay_ok=A7[H]);
		if AS==0:ck['prod_s20_512_audit_ok']=AT[H]
		ok_=b(ck.values());T(j.dumps(E(track=J,part=D,checks_ok=ok_,all_ok=ok_,checks=ck,replay=A7,prod_s20_512_audit=AT,elapsed_s=C(time.time()-Y,3))));return
	if D==BO:
		AR=N(L.get('u',-3));AR=AR if AR in(-3,5)else-3;A7=Ad.regen_stats(AR,N(L.get('j0',0)),N(L.get(AE,60)));p=E(tower_ok=A7['tower_ok'],model_consistent_ok=b(A['first_moment_ci95'][0]<=1<=A['first_moment_ci95'][1]and A['lattice_ci95'][0]<=1<=A['lattice_ci95'][1]for A in A7['by_L'].values()));W=b(p.values());T(j.dumps(E(track=J,part=D,checks_ok=W,all_ok=W,checks=p,regen=A7,elapsed_s=C(time.time()-Y,3))))
		if not W:raise AG(1)
		return
	if D=='boot_evidence':
		uv=N(L.get('u',-3));uv=uv if uv in(-3,5)else 0;nlat=q(AA(N(L.get(AE,600)),1),600);Bu=AB.lll_eb_replay_audit(AX(2));AU=AB.prod_df_sg_bridge_audit(4000);Bv=E(status=A3,how_to_run={s:D,'u':-3,AE:600});Bw=E(status=A3,how_to_run={s:D,'u':5,AE:600});checks=E(prod_lll_eb_replay_ok=Bu[H],dp_quadrature_check_ok=AU[H])
		if uv==-3:Bv=AB.matched_3g_accept_audit(-3,nlat);checks['mini_3g_iid_m3_ok']=Bv[H]
		elif uv==5:Bw=AB.matched_3g_accept_audit(5,nlat);checks['mini_3g_iid_p5_ok']=Bw[H]
		AJ=b(checks.values());T(j.dumps(E(track=J,part=D,u=uv if uv in(-3,5)else None,lattices=nlat if uv in(-3,5)else 0,checks_ok=AJ,all_ok=AJ,checks=checks,prod_lll_eb_replay=Bu,mini_3g_iid_m3=Bv,mini_3g_iid_p5=Bw,dp_quadrature_check=AU,prod_s20_512_audit=E(status=A3,how_to_run={s:AZ,'j0':0}),elapsed_s=C(time.time()-Y,3))))
		if not AJ:raise AG(1)
		return
	if D=='hx':
		Am=N(L.get(Ba,13));A_=N(L.get(Bb,901));Cc=N(L.get('m',10));At=N(L.get(AE,8));AK=BU.run_hx_1d_kernel_z6(log2U=q(AA(Am,11),17),seed=A_,m=Cc,n=At);Z.HT_SEED_BASE=N(L.get(An,0))or 5;AU=Z.verify_v20_lat_b2_and_srt(seed=20261121);AT=CF(a(i/A1));p=E(hx_z6_ok=AK[H],unplanted_5sm_bw_dlp_and_schur_ok=AK[H],v20_lat_b2_and_srt_ok=AU[H],s3a_c6_kernels_and_sectors_ok=AT[H]);W=b(p.values());T(j.dumps(E(track=J,part=D,checks_ok=W,all_ok=W,checks=p,hx_z6=AK,v20_lat_b2_and_srt=AU,s3a_c6_kernels_and_sectors=AT,elapsed_s=C(time.time()-Y,3))))
		if not W:raise AG(1)
		return
	if D=='exact_w2d':
		C3=A5.verify_exact_w2d_default(M);W=C3[H];T(j.dumps(E(track=J,part=D,checks_ok=W,all_ok=W,checks=E(exact_w2d_default_ok=C3[H]),exact_w2d=C3,elapsed_s=C(time.time()-Y,3))))
		if not W:raise AG(1)
		return
	Af=D==BN;Ah=M.verify_tower_algebra_and_crt()if not Af else Ac;v=M.verify_exhaustive_fd(R2=5e1)if not Af else Ac;By=Ar.verify_nonprim_hnf_witnesses()if not Af else Ac;AL=k.verify_12d_descent_lattices()if Af else Ac
	if Af:
		Ai=k.verify_c6_pgf_and_hea_campaign();Aj=DESC.verify_deg8_dispersion_and_prod_yield(seed=20261120);A8=AH.verify_c6_adaptive_h5_live();Ak=AH.verify_h5c_omitted_incidence();Bz=k.verify_live_trim_pair();B_=DESC.verify_v40_descent(M,A5._count_segs(a(i/A1)));p=E(v40_descent_ok=B_[H],h5c_omitted_incidence_ok=Ak[H]and DESC.G_HI_ONE_ON,descent_12d_lattices_24sq_24boot_ok=AL[H]and AL['prenorm_gate_uniform_ok']and AL['all_24_sq_reduced_live_by_bareiss_910']and AL['all_24_boot_bareiss_910_certified']and AL['boot_candidates_gated']==3456,deg8_dispersion_and_prod_yield_ok=Aj[H]and Aj['tower_u5_p27631_r27481_deg8_frec_verified']and Aj['all_100_above_fb_1024']and Aj['live_6_deg8_ideals_and_2hop_d2_exact'],c6_adaptive_h5_live_ok=A8[H]and A8['strict_k1_zero_retry_protocol']and A8['live_k1_zero_retry_ok']and A8['live_witnesses_replayed']==3 and A8['after_fail_total']==1856 and A8['pooled_oe_fail']<.85,c6_pgf_usable_depth2_and_hea_campaign_ok=Ai[H]and Ai['exact_ideal_primitivity_checked']and Ai['live_4_depth2_2hop_chains_exact']and Ai['unified_bareiss_910_used'],live_trim_pair_ok=Bz[H]);W=b(p.values());T(j.dumps(E(track=J,part=D,checks_ok=W,all_ok=W,checks=p,descent_12d_lattices=AL,deg8_dispersion_and_prod_yield=Aj,c6_adaptive_h5_live=A8,h5c_omitted_incidence=Ak,c6_pgf_campaign=Ai,live_trim_pair=Bz,v40_descent=B_,elapsed_s=C(time.time()-Y,3))))
		if not W:raise AG(1)
		return
	_r=lambda p,x=None,**k:E(status=A3,how_to_run=E({s:p},**k),**(x or{}));_k=lambda p,**k:E(ok=V,status=A3,how_to_run=E({s:p},**k))
	Cd=k.verify_trim_pairs();x=_r('filtsim',which='h3');C0=_r('filtsim',which='hnf');Au=_r('filtsim',which='rel');AI=_k(AF);w=_r('filtsim',E(ladder_replay={s:'filtsim','which':'ledger'},ladder_evidence={s:'filtsim','which':'l'}));AK=_r('hx',E(full_replay={s:'hx',Ba:15}),log2U=13)
	X=_r(AF);AQ=_r('d1');u=_k(AF);h=_k(AF);AO=_k(AF);AP=_k(AF);Ak=_r(BN);C1=_r(AF);t=_r('filtsim',E(e8_replay={s:'filtsim','which':'e8'}),which='ht');BW=_r('pt',E(full_replay=[{s:'pt','which':q_}for q_ in('core','t5','pop')]),which='light');C2=_r('filtsim',E(e8_replay={s:'filtsim','which':'e8'}),which='ht');pt_core_record=_r('pt',E(phase_replays=[{s:'pt','which':q_}for q_ in('core','t5','pop')]),which='core');e8_handoff_record=_r('filtsim',E(pop_replay={s:'filtsim','which':'ht'}),which='e8');filtsim_ledger_record=_r('filtsim',E(ladder_evidence={s:'filtsim','which':'l'}),which='ledger')
	_mn=lambda u:E(ok=V,status=A3,how_to_run={s:BO,'u':u,'j0':0,AE:60},note=f'freshly regenerates 60 u={u:+d} miniature lattices from scratch and computes their first-moment/lattice ratios; no stored miniature records are shipped')
	AN=Ar.verify_dist_handoff(a(i));Ce=AB.alpha16();BX=_mn(5);Cf=_mn(-3);A=M.compute_ledger(track=J,use_db=R,c_tail_z6=364.);C3=_r('exact_w2d');C4=A5.verify_ls64_kernels(a(i/A1),full=V);Cg=_r('hx');C5=DESC.verify_cells_theta(M.load_data()[G]);C6=DESC.verify_boot_gate_knapsack(A[G],M.load_data()[G]);AC=M.load_data()[B6];Ch=AC['bins'];Ci=AC['nonprim_bins'];Cj=O(A[2]for A in Ch)==AC[BM]and O(A[1]for A in Ci)==AC[BL]and AC['n_in']==2000000 and AC[BM]+AC[BL]==2000000 and By[H];C7={};C8=R
	for(C9,CA)in K[m].items():CG=A[m][C9];AJ=CG<=z(CA)+1e-12;C7[C9]=E(computed=C(CG,9),declared=CA,ok=AJ);C8&=AJ
	BY,Cl=Z.fp_prices_from_kernels(a(i/A1));CH=E(counted_k0_to_k10=BY,charged_FP_CL=Z.FP_CL,root_k11_charged=Z.FP_CL[11],match=b(0<=BY[A]<=Z.FP_CL[A]for A in AX(11))and Z.FP_CL[11]>=AA(BY[2:]));CI=Z.wheel_prices_from_kernels(a(i/A1));CJ=E(counted=CI,charged=Z.WHEEL_OPS,match=b(0<=CI[A]<=Z.WHEEL_OPS[A]for A in Z.WHEEL_OPS));CK=E(status=A3,how_to_run={s:'descbk','which':'all_on'},state_replays=['all_on','all_off','PAIR_off','FIXB_off','OMEGA_off','IDEAL_off','SCANZERO_off','HIT_off'])
	p=E(fp_node_prices_counted_from_kernels_ok=CH['match'],wheel_prices_counted_from_kernels_ok=CJ['match'],algebra_sigma_w_and_crt_ok=Ah[H]and Ah['ntt3_shoup_butterfly_ok']and Ah['ntt3_garner_crt_ok']and Ah['ntt3_r4_r3_shoup_conv_ok'],exhaustive_fd_pure_int_bijection_ok=v[H]and v[BP]and v['sigma_inv_exact']and v['max_order_dedekind_ok']and v['exact_frac_enum_ok']and v['certified_interval_ok']and v['global_hexagon_proof_ok']and v['unit_index1_proved'],trim_pairs_ok=Cd[H],split_crt_norms_and_mp_rt_ok=AI[H],live_z6_la_5limb_barrett_ok=u[H],live_mont5_cios_and_suyama12_ecm_ok=h[H],pool_all_active_200k_ok=Cj,live_64row_pure_k1_boole_wald_dag_ok=A[G][H]and A[G]['nodes']==1036 and A[G]['mode']=='pure_k1_boole_wald_iid_dp_boot'and A[G]['p0_floor']==.001 and A[G]['p0_min']>=.001 and A[G][CD]<=.6 and A[G][CR]<=2.5 and A[G]['mu_min']>=5e2 and A[G]['p0_max']<=.005 and A[G]['p_node_abort']==A2 and A[G]['p_repeat_loss']<1e-10 and A[G]['p_descent_fail']<1e-10 and A[G]['desc_cap_log2']==112.,rows_ok=C8,exp_run_ok=A[S]<=z(K[S])and l.log2(O(2.**z(A)for A in K[m].values()))<=z(K[S])and l.log2(y+A[A9]/(1<<64)*2.**z(K[S]))<=z(K[n]),success_ok=A[BK]>=z(K[AV])and A[Al]==K[AV],gate_K_ok=A[A9]==K[Ay]and A[Bj]and A['gate_prev_fails'],claim_ok=A[c]<=z(K[n])and N(A[Ap])<=N(K[Ap]),ram_ok=A[F][BJ]<=96.9199 and A[F][BJ]<1e2 and A[F]['peak_global_ram_cap_log2']<=96.9199 and A[F][d][H]and A[F]['n_sc_nodes_exp']==47 and A[F]['cs_blocks_max']<1<<26 and A[BI]['storage_cap_abort']==A2 and A[F][BH]<=63.95 and A[F][BG]<=63.99 and A[F][BF]<=50.4512 and A[F]['score_arena_log2']<64. and A[F][BA]<=61.2 and A[F][BE]<=56.7 and A[F][d][AW]['bcoord_node_lt_2_64']and A[P][BD]<=61.2187 and A[P]['fits_1own']and A[G][BC]<=60.3102 and r(A[G][BC]-C(l.log2(M.pbits(0,A[G][BB],A4)/8.),4))<.0001 and A[G][Ao]<=63.3102 and r(A[G][Ao]-C(l.log2(8.*M.pbits(0,A[G][BB],A4)/8.),4))<.0001 and A[F][d][AW]['stageb_g_fits_ok']and A[F][d][AW]['f_node_lt_2_64']and A[F][d]['stageb_g_L']==8 and A[F][d]['f_node_L']==50 and __import__(d).STAGEB_G_SP>=l.ceil(M.pbits(0,M.OP[CS],M.KH_G_CAP)/64.)and __import__(d).F_NODE_SP>=l.ceil(M.pbits(0,M.F2_B1,M.KH_F_CAP)/64.)and __import__(d).F_NODE_SP_S2>=l.ceil(M.pbits(M.F2_B1,M.OP[CT],M.KH_F_CAP)/(64.*M.F2_KS2))and A[F][d][B9]<=63.95 and A[F][d][AW]['machine_lt_2_100']and AA(A[F][BH],A[F][BG],A[F][BF],A[F][d][B9],A[F][BA],A[F][BE],A[P][BD],A[G][Ao])<64.,geo_consistency_ok=r(A['pool']['frac_reg_analytic']-A['pool'][Bi])<.005 and A[F]['max_sb']<=8 and A[F]['sup_nf_bits']<448. and A[F]['sup_ng_bits']<=512. and A[F]['log2_Na_shell']<47.,manifest_subbounds_ok=A[F][Ax]<=87.659047 and A[P][BD]<=59.4541 and A[G][CD]<=.529 and A[G][CR]<=2.12 and 30e1<=A[F]['Ra']<=41e1 and A[F]['Rb_GA']<=497.56 and A[o]['rep_lo']<=1.15 and A[o]['occ_sb']==A2 and A[o]['hi_ap']==A2 and A[o][BR]<=4.75 and A[o][CC]<=1.15 and A[o]['scan_zero']<=.23 and A[o]['cof']<=1.65 and A[o]['total']<=8.5,peel_ok=not A[P]['peel']['stalls']and A[P]['peel']['exc_crit']<M.OP[CU])
	B=A[G];Av=E(A[m]);Av[Aa]=B['boot_two_log_if_charge8'];B['claim_if_boot_charge_8']=C(l.log2(A4+A[A9]/2.**64*2.**l.log2(O(2.**A for A in Av.values()))),6);Av[Aa]=B['boot_two_log_if_survivors_x4'];B['claim_if_boot_survivors_x4']=C(l.log2(A4+A[A9]/2.**64*2.**l.log2(O(2.**A for A in Av.values()))),6)
	p.update(cells_exact_ok=C5[H],boot_gate_knapsack_ok=C6[H],boot_kept_rule_ledger_ok=B['boot_dp_lattices']==4096 and B['boot_charge']==4. and B['boot_dp_surv_monotone']and B[Bf]==A2 and B['boot_dp_first_moment_factor']-3.*B['boot_dp_first_moment_factor_se']>=A4 and B['boot_dp_first_moment_exact_nl']-3.*B['boot_dp_first_moment_exact_nl_se']>=A4 and B[Bl]+3.*B[Bk]<=2. and B[Bl]+3.*B[Bk]<=B[B8]/2. and B[B8]>=A4)
	p.update(ls64_default_ok=C4[H],ntt55_harvey4p_ok=AO[H],v75_bound_q2_and_mont4_ok=AP[H],boot_2gate_ok=B['boot_2gate_on']and B[Az],boot_3gate_ok=B['boot_3gate_on']and B[Az],boot_1cand_cap_ok=DESC.BOOT_1CAND_CAP_ON and not B['boot_sg_on']and B['boot_sg_n_gates']==3 and B[Bf]==A2 and B['boot_dp_fix_ir']<=2e9 and DESC.BOOT_ALPHA_G==A2 and B[Az],dist_handoff_ok=AN[H],bot_subbins_ok=B['bot_subbins_on']and B['bot_subbins_n']==92 and B['bot_subbins_part_err']<1e-12 and B['bot_subbins_mu_min']>=1500 and B['bot_subbins_p0_max']<=.002)
	for Cm in('split_crt_norms_and_mp_rt_ok','live_z6_la_5limb_barrett_ok','live_mont5_cios_and_suyama12_ecm_ok','ntt55_harvey4p_ok','v75_bound_q2_and_mont4_ok'):p.pop(Cm,None)
	_kn=_r(AF,E(note=AY));_sn=['plain_dickman_rho','conservative_lat_b2_plus10','conservative_srt_030_cap','flat_shared_arena_ref','de_bruijn_tighter_cap'];_be=lambda u:_r('boot_evidence',E(note='one 600-lattice tower per invocation'),u=u,n=600)
	W=b(p.values());e=E(pt_light=BW,ht_pool=C2,dist_handoff=AN,exact_w2d_default=C3,ls64_default=C4,ntt55_harvey4p=AO,v75_bound_q2_and_mont4=AP,desc_b1_6d6d=AQ,h5c_omitted_incidence=Ak,crt_sm_r2=C1,s3a_c6_kernels_and_sectors=Cg,descent_cells_theta=C5,boot_gate_knapsack=C6,boot_dp_replay=_kn,boot_dp_small_primes=Ce,boot_mini_replay=Cf,boot_mini_stats=BX,track=J,part=D,checks_ok=W,all_ok=W,checks=p,algebra=Ah,exhaustive_fd=v,swar_sb_u7_stageB=_kn,v20_lat_b2_and_srt=t,fp_kernel_prices=CH,wheel_kernel_prices=CJ,v25_upgrades=_kn,v32_upgrades=_kn,live_pool_hnf_subsample=C0,live_genuine_c6_rel_filter=Au,live_bareiss_12d_lll=X,live_mont5_cios_and_suyama12_ecm=h,live_z6_la_kernels=u,descbk=CK,nonprim_hnf_witnesses=By,diagnostics_part=_r(BN,E(checks=['v40_descent_ok','h5c_omitted_incidence_ok','descent_12d_lattices_24sq_24boot_ok','deg8_dispersion_and_prod_yield_ok','c6_adaptive_h5_live_ok','c6_pgf_usable_depth2_and_hea_campaign_ok','live_trim_pair_ok'],note='H5 scoped diagnostics (ADAPTIVE.md section 2) are not run in the default run (time limit); run them with part diagnostics')),h3_scaling_and_nu_h=x,split_crt_norms_and_mp_rt=AI,live_filtsim_z6=w,hx_unplanted_5sm_bw=AK,ledger=E(rows=C7,exp_run=C(A[S],9),exp_run_decl=K[S],success=C(A[BK],8),success_decl=A[Al],success_decl_file=K[AV],gate_K=A[A9],gate_passes=A[Bj],claim=C(A[c],9),claim_decl=K[n],score_numerator=K[Ap],fail_terms=A[BI]),geometry=A[F],per_cell=A[o],la=A[P],descent=A[G])
	e['pt_core']=pt_core_record;e['e8_handoff']=e8_handoff_record;e['filtsim_ladder']=filtsim_ledger_record;e['descent_b2_fp_dfs']=_r('desc_b2',E(modes=['core','peak','hi','dense']),which='core');e['ablation']=_r('ablation',E(state_replays=['shipped_all_on','SECTORS_off','LISTS_LS64_off','EMIT7_off','PT_off','L_LA_off','SM_CRT_off','PJ719_off','CANON_off','BOUND_CELL_Q2_off','LA_MONT4_off','F0_67_off','BOT_SUBBINS_off','KNAP_S4_off','BOOT_1CAND_CAP_off','BOOT_3G_off','DESC_B1_6D6D_off','C47_RPN_off','TG_CSR_off']),which='shipped_all_on');e['sensitivity']=_r(B7,E(states=_sn),which='plain_dickman_rho');e['boot_evidence_m3']=_be(-3);e['boot_evidence_p5']=_be(5)
	if D=='full':e[B7]=_r(B7,E(states=_sn))
	BZ=e[G].get('boot_knap')
	if isinstance(BZ,E):CQ=E((A,B)for(A,B)in BZ.items()if A not in(_A,'w_vals','phi_vals','c_vals'));CQ['n_rows']=len(BZ.get(_A,()));e[G]=E(e[G],boot_knap=CQ)
	if isinstance(e.get(Aw),E):e[Aw]=E((A,B)for(A,B)in e[Aw].items()if A!=Bg)
	if isinstance(e.get(Bc),E):
		AD=E(e[Bc])
		if isinstance(AD.get(Bd),E):AD[Bd]=E((A,B)for(A,B)in AD[Bd].items()if A!='d_vec')
		if isinstance(AD.get(Be),E):AD[Be]=E((A,E((A,B)for(A,B)in B.items()if A!='d_vec'))for(A,B)in AD[Be].items())
		e[Bc]=AD
	e['elapsed_s']=C(time.time()-Y,3);T(j.dumps(e))
	if not W:raise AG(1)
if __name__=='__main__':main()