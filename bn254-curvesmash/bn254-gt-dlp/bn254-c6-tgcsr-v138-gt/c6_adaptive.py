A1=enumerate;t=abs;o=pow;j=range;J=sum;V=round;D=len;q=None;BQ='MONT5_ROUND';BM=reversed;w='ret';v=':';r=',';AE=all;AD=next;A5=any;y=t;u=sorted;k=float;n=list;l=zip;h=dict;X=A1;W=set;U=min;T=True;R=False;Q=tuple;P=1.;N=q;L=max;O=V;I=.0;H=int;E=o;B=J;C=D;A=j;import base64,json,lzma,math as G,stor_bound as Cc;from pathlib import Path;from fractions import Fraction as F
def B3():
	K,F,C=6e1,P,.1;H=.5*K/F;B=lambda t:(P+H*(P-t))**-F
	for L in A(81):G=L/1e2;assert .1*G+.9*G**100<=B(G)+1e-12
	assert .1>B(C)+.05;D=B(I)+C
	for E in A(2,65):J=U(.8,(E-1)*(P+P/H)/(E-1+F));D=U(D,U(P,B(J)/J**(E-1))+C**E)
	assert D>=.1-1e-12;return h(pgf_psi_invalid=O(B(C),5),true_fail=.1,tr_bound=O(D,5),tr_valid=T)
def verify_c6_adaptive_h5_live():
	import model_bn254_v6 as D,verify_bn254_v6 as w,descent_bn254_v6 as B2;AO=B3();J=D.load_data()['adaptive_h5'];B4,x,B5,g=J['names'],J['cal_tbl'],J['after_by_set'],J['first_stats']
	def z(si,cs,cb):
		D=f"{si}:{cs}:{cb}"
		if D in x:A,B,C=x[D];return B/A,C/A
		A=B=C=0
		for(E,(F,G,I))in x.items():
			L,J,K=map(H,E.split(v))
			if J==cs and K==cb:A+=F;B+=G;C+=I
		return B/A,C/A
	AP={};AQ=AR=AS=AT=A0=AU=AV=AW=0
	for(V,B6)in X(B4):
		i=B5[V];AX=C(i);AY=B(A[1]for A in i);AZ=B(A[3]for A in i);Aa=B(A[4]for A in i);A1=A2=A3=A4=I
		for(Y,B7,B8,Y,Y,B9,Ab)in i:Ac=[B9]+([Ab]if Ab else[]);A1+=B7;A2+=B(z(V,A>>5,A&31)[0]for A in Ac);A3+=B8;A4+=B(z(V,A>>5,A&31)[1]for A in Ac)
		Ad,Ae=A1/A2,A3/A4;assert Ad<.9 and .9<Ae<1.1;AP[B6]=h(roots=g[V][2],first_n=g[V][0],first_fail=g[V][1],after_n=AX,after_fail=AY,oe_fail=O(Ad,3),oe_work=O(Ae,3),sh_prev=AZ,sh_run=Aa);A0+=AX;AU+=AY;AQ+=A1;AR+=A2;AS+=A3;AT+=A4;AV+=AZ;AW+=Aa
	A6,Af=AQ/AR,AS/AT;assert A0==1856 and A6<.85 and .95<Af<1.05;b=J['conc_rows'];assert C(b)==10 and L(A[5]for A in b)<15. and L(A[6]for A in b)<3.;c,K,j,Ag=H(J['u_t']),H(J['p_t']),H(J['lx_b']),H(J['ns_max']);Ah=1<<j;d,e=D.ZK_NUM,D.W_COEFFS;Ai=[-4-A if B==0 else-A for(B,A)in X(e)];BA=D._ppow_h([0,1,0,0,0,0],K,K);Aj=D._ppow_h(BA,K,K);Ak=D._ppow_h(Aj,K,K);BB=D._ppow_h(Ak,K**3,K);BC=[c*A%K for A in e];Z=BC;A7=[1,0,0,0,0,0]
	for Y in A(6):A7=D._pmul_h(A7,Z,K);Z=D._ppow_h(Z,K,K)
	A8=K==1+6*c and BB==[0,1,0,0,0,0]and Aj!=[0,1,0,0,0,0]and Ak!=[0,1,0,0,0,0]and E(A7[0],(K-1)//2,K)==K-1;assert A8;Al=[F(A,3)for A in D.SIGMA_NUM];A9=[[F(1)]+[F(0)]*5,Al]
	for Y in A(4):A9.append(D._pmul_h_q(A9[-1],Al))
	Am=Q(Q(H(3*A9[A][B])for A in A(6))for B in A(6));BD=[[1 if B==A else 0 for A in A(6)]for B in A(6)];An=D._isp;Ao=G.sumprod
	def f(n,p):
		n%=p
		if n==0:return 0
		if E(n,(p-1)//2,p)!=1:return-1
		if p%4==3:A=E(n,(p+1)//4,p);return U(A,p-A)
		B,I=p-1,0
		while B%2==0:B//=2;I+=1
		G=2
		while E(G,(p-1)//2,p)!=p-1:G+=1
		J,K,C,A=I,E(G,B,p),E(n,B,p),E(n,(B+1)//2,p)
		while C!=1:
			H,F=1,C*C%p
			while F!=1:F=F*F%p;H+=1
			D=E(K,1<<J-H-1,p);J,K,C,A=H,D*D%p,C*D*D%p,A*D%p
		return U(A,p-A)
	M=D._mh_int
	def m(p):C=Q(Ao(A,p)for A in Am);E=Q(Ao(A,C)for A in Am);D=M(M(p,C),E);A=-(D[2]//729);B=D[0]//729-2*A;return B,A,B*B+2*A*A
	AA={}
	def S(p):
		A=AA.get(p)
		if A is not N:return A
		if p<=3 or p&7 not in(1,3)or D._ppow_h([0,1,0,0,0,0],p,p)!=[0,1,0,0,0,0]:AA[p]=N;return
		B=f(-2,p);C=p-B;F=D._roots_mod(D.H_COEFFS,p);G=AD(A for A in F if(2+w._eval_poly_mod(e,A,p))%p==B);H=AD(A for A in F if(2+w._eval_poly_mod(e,A,p))%p==C);A=B,C,(G,H),(f(2+B,p),f(2+C,p)),(f(E(c*(B-2)%p,-1,p),p),f(E(c*(C-2)%p,-1,p),p));AA[p]=A;return A
	Ap={(H(A),H(B))for(A,B)in J['ret_f_split']};Aq={(H(A),H(B))for(A,B)in J['ret_g_split']};BE={(H(A),H(B))for(A,B)in J['ret_f_ns']};BF={(H(A),H(B))for(A,B)in J['ret_g_ns']};k=u({A for(A,B)in Ap}|{A for(A,B)in Aq});Ar=D._primes_upto(Ah);AB=W(k);AC=[];As={}
	for P in Ar:
		if P<=Ag and P not in AB:
			if S(P)is N:AC.append(P);As[P]=f(-2,P)if P>3 and P&7 in(1,3)else-1
			else:k.append(P);AB.add(P)
	for P in k:S(P)
	def AE(xs):
		B=xs;B=n(B)
		while C(B)>1:B=[B[A]*B[A+1]if A+1<C(B)else B[A]for A in A(0,C(B),2)]
		return B[0]
	BG,BH,BI=AE(AC),AE(k),AE([A for A in Ar if A>Ag and A not in AB]);AF=[];Z=[0]*6
	def At(idx,rem):
		B=idx
		if B==6:
			if A5(Z):AF.append(Q(Z))
			return
		D=G.isqrt(rem)
		for C in A(-D,D+1):Z[B]=C;At(B+1,rem-C*C)
	At(0,H(J['ball_r2']));assert C(AF)==H(J['ball_pts'])==484;BJ=[Q((B,A)for(B,A)in X(A)if A)for A in AF]
	def Au(n,c0,c1,sd):
		B=n;F=BE if sd==0 else BF;H=Ap if sd==0 else Aq;I=G.gcd(B,BG)
		if I>1:
			for A in AC:
				if I%A==0:
					while B%A==0:B//=A
					C=As[A]
					if C>=0:
						D=(c0+c1*C)%A==0;E=(c0+c1*(A-C))%A==0
						if not D and not E or D and(A,0)not in F or E and(A,1)not in F:return
					elif(A,0)not in F:return
		J=G.gcd(B,BH)
		if J>1:
			for A in k:
				if J%A==0:
					while B%A==0:B//=A
					C,K=S(A)[0],S(A)[1];D=(c0+c1*C)%A==0;E=(c0+c1*K)%A==0
					if not D and not E or D and(A,0)not in H or E and(A,1)not in H:return
		if G.gcd(n,BI)>1:return
		return B
	def Av(cof,nw,km):
		K=cof
		if K==1:return[]
		if km<=0 or K.bit_length()>nw*km:return
		O=1<<nw;I=[];L=[K]
		while L:
			B=L.pop()
			if B==1:continue
			if An(B):
				if B>O or B<=Ah or S(B)is N:return
				if B not in I:
					if C(I)>=km:return
					I.append(B)
			else:
				J=N
				for H in A(1,32):
					E=D=2;F=1
					while F==1:
						M=1;P,Q=E,D
						for R in A(16):E=(E*E+H)%B;D=(D*D+H)%B;D=(D*D+H)%B;M=M*(E-D)%B
						F=G.gcd(M,B)
						if F==B:
							E,D,F=P,Q,1
							while F==1:E=(E*E+H)%B;D=(D*D+H)%B;D=(D*D+H)%B;F=G.gcd(y(E-D),B)
					if 1<F<B:J=F;break
				if J is N:return
				L.extend((J,B//J))
		return I
	o={}
	def AG(sd,q,oi,nw,km):
		J=sd;L=J,q,oi,nw,km
		if L in o:return o[L]
		Ad,Ae,AH,AI,AJ=S(q);AK=AH[oi];AL=AI[oi]if J==0 else AJ[oi];s=[w._eval_zk_mod([1 if A==B else 0 for A in A(6)],AK,q)for B in A(6)];A6=E(s[0],-1,q);I=[[0]*12 for A in A(12)];I[0][0]=q
		for H in A(1,6):I[H][H]=1;I[H][0]=-s[H]*A6%q
		for H in A(6):I[6+H][6+H]=1;I[6+H][0]=AL*s[H]*A6%q
		B2.bareiss_lll_12d(I,BD,1,1,R);A7=Q(B(I[0][A]*d[A][C]for A in A(6))for C in A(6));A8=Q(B(I[0][6+A]*d[A][C]for A in A(6))for C in A(6));t=A9=N
		for AA in A(1,12):
			AB=Q(B(I[AA][A]*d[A][C]for A in A(6))for C in A(6));AC=Q(B(I[AA][6+A]*d[A][C]for A in A(6))for C in A(6))
			if M(A7,AC)!=M(A8,AB):t,A9=AB,AC;break
		if t is N:o[L]=[];return[]
		AM=[Q(A//3 for A in M(d[A],t))for A in A(6)];AN=[Q(A//3 for A in M(d[A],A9))for A in A(6)];u=[]
		for AO in BJ:
			O,P,U,V,W,X=A7;Y,Z,a,b,f,g=A8
			for(H,G)in AO:
				D,F=AM[H],AN[H]
				if G==1:O+=D[0];P+=D[1];U+=D[2];V+=D[3];W+=D[4];X+=D[5];Y+=F[0];Z+=F[1];a+=F[2];b+=F[3];f+=F[4];g+=F[5]
				elif G==-1:O-=D[0];P-=D[1];U-=D[2];V-=D[3];W-=D[4];X-=D[5];Y-=F[0];Z-=F[1];a-=F[2];b-=F[3];f-=F[4];g-=F[5]
				else:O+=G*D[0];P+=G*D[1];U+=G*D[2];V+=G*D[3];W+=G*D[4];X+=G*D[5];Y+=G*F[0];Z+=G*F[1];a+=G*F[2];b+=G*F[3];f+=G*F[4];g+=G*F[5]
			v=O,P,U,V,W,X;x=Y,Z,a,b,f,g
			if not A5(v)or not A5(x):continue
			h=Q(A//3 for A in M(v,v));i=Q(A//3 for A in M(x,x))
			if J==0:y=M(Ai,i);j,k,l=m(Q(h[A]+y[A]for A in A(6)))
			else:z=M(e,h);j,k,l=m(Q(c*z[A]-i[A]for A in A(6)))
			if l%q!=0 or l==0:continue
			AD=Au(l//q,j,k,J);n=Av(AD,nw,km)if AD is not N else N
			if n is N:continue
			if J==0:z=M(e,h);p,r,A0=m(Q(c*z[A]-i[A]for A in A(6)))
			else:y=M(Ai,i);p,r,A0=m(Q(h[A]+y[A]for A in A(6)))
			AE=Au(A0,p,r,1-J)if A0 else N;A1=Av(AE,nw,km-C(n))if AE is not N else N
			if A1 is N:continue
			(AP,AQ,AR),(AS,AT,AU)=((n,j,k),(A1,p,r))if J==0 else((A1,p,r),(n,j,k));A2=[];K=T
			for(AF,AV,AW,AX)in((0,AP,AQ,AR),(1,AS,AT,AU)):
				for A3 in AV:
					AY,AZ,_,Aa,Ab=S(A3);AG=0
					for(A4,Ac)in((0,AY),(1,AZ)):
						if(AW+AX*Ac)%A3==0:
							if(Aa[A4]if AF==0 else Ab[A4])<=0 or C(A2)>=km:K=R;break
							A2.append((AF,A3,A4));AG+=1
					if not K or AG==0:K=R;break
				if not K:break
			if K:u.append(A2);break
		o[L]=u;return u
	def Aw(sd,q,oi,nw,km,dsh,rec=R):
		G=AG(sd,q,oi,nw,km);A=1
		if not G:return R,A,([],0,0)
		B=G[0]
		if not B:return T,A,([[0,0,0,0,0]]if rec else[],0,0)
		D=T;E=0;F=0;I=0
		for(N,J,O)in B:
			F+=1;P=J.bit_length();K=L(j,P-dsh);Q=0 if K==j else 1;M,S,(X,U,V)=Aw(N,J,O,K,Q,dsh,R);E+=S;F+=U;I+=(0 if M else 1)+V
			if not M:D=R;break
		A+=E;W=[[0,H(not D),E,C(B),0]]if rec else[];return D,A,(W,F,I)
	AH=0
	for(V,AI,AJ,AK,BK,BL,BM,Ax)in J['live_witnesses']:Ay,Y,(p,Y,Y)=Aw(AI,AJ,AK,BK,BL,BM,T);assert p and p[0][0]==0 and p[0][1]==Ax[0][1]and p[0][3]==Ax[0][3];AH+=1
	a=[];l=(1<<16)+1
	while C(a)<64:
		if An(l):
			AL=S(l)
			if AL is not N:
				for q in(0,1):
					if AL[3][q]>0:a.append((0,l,q))
					if AL[4][q]>0:a.append((1,l,q))
		l+=2
	a=a[:64];r=s=AM=Az=t=0;AN=I
	def A_(sd,q,oi,nw,km,dsh):
		M=AG(sd,q,oi,nw,km);A=1
		if not M:return R,R,A,0,0,0,I
		N=M[0]
		if not N:return T,T,A,0,0,0,I
		B=T;C=0;D=0;E=0;F=0;G=I
		for(H,J,O)in N:
			D+=1;P=J.bit_length();K=L(j,P-dsh);Q=0 if K==j else 1;G+=z(0,H,P)[0];U=AG(H,J,O,K,Q)
			if not U:C+=1;F+=1;E+=1;B=R;break
			S,a,V,W,X,Y,Z=A_(H,J,O,K,Q,dsh);C+=V;D+=W;E+=(0 if S else 1)+X;F+=Y;G+=Z
			if not S:B=R;break
		A+=C;return B,T,A,D,E,F,G
	for(AI,AJ,AK)in a:
		Ay,BN,BS,BO,BP,BQ,BR=A_(AI,AJ,AK,16,2,1)
		if Ay:s+=1
		if BN:r+=1
		AM+=BO;Az+=BP;t+=BQ;AN+=BR
	B0=t/L(AN,1e-12);B1=r==s+t and r>=25 and s>=18 and AM>=15 and B0<=.85;return h(ok=AH==3 and B1 and A8 and AO['tr_valid'],strict_k1_zero_retry_protocol=T,live_k1_zero_retry_ok=B1,k1_17b_roots=C(a),k1_17b_nonempty=r,k1_17b_completed=s,k1_17b_reached_children=AM,k1_17b_slot_zeros=t,k1_17b_exp_p0_sum=O(AN,3),k1_17b_direct_slot_oe_p0=O(B0,4),k1_17b_child_fails=Az,threshold_counterexample=AO,tower_u2_p13_verified=A8,roots_total=B(A[2]for A in g),first_attempts_total=B(A[0]for A in g),after_fail_total=A0,after_fail_failures=AU,pooled_oe_fail=O(A6,4),boole_union_attempt_oe=O(A6,4),pooled_oe_work=O(Af,4),shared_prev_total=AV,shared_run_total=AW,conc_bins_checked=C(b),max_C_emp=L(A[5]for A in b),max_C_bday=L(A[6]for A in b),live_witnesses_replayed=AH,per_setting=AP)
def verify_h3_scaling_and_nu_h():
	import model_bn254_v6 as D;M=D.load_data()['filtsim_raw'];N='m184_z6_64.00_64.00_e0.00880_W13_';J=[A for A in(25,26,27,28,29,30,31,32,33)if f"{N}{A}"in M];S=[];g=[];u=[];A9=[];v=T;w=T;i=10**9
	for Ar in J:
		Z=M[f"{N}{Ar}"];j=C(Z);S.append(B(A[1]for A in Z)/j);g.append(B(A[2]for A in Z)/j);m=[]
		for H in Z:
			if C(H)>=12:
				AA,AB,AC,AD,AF,AG=H[6],H[7],H[8],H[9],H[10],H[11]
				if y(AA+(AB+AC+AD+AF)/AG-P)>=.0005:v=R
				As,At=(D.C_M4_TG,D.C_SCALE_TG)if D.TG_CSR_ON else(4.*D.C_UNIT_5,D.C_GEN_1);m.append(AA*D.C_UNIT_5+(AB*2.*D.C_UNIT_5+AC*3.*D.C_UNIT_5+AD*As+AF*At)/AG)
				if C(H)>=14 and(H[12]!=0 or H[13]!=0):w=R
				if C(H)>=15:i=U(i,H[14])
			elif C(H)==8:m.append(H[7])
			else:m.append(H[6]*D.C_UNIT_5+(P-H[6])*(D.C_SCALE_TG if D.TG_CSR_ON else D.C_GEN_1))
		u.append(B(m)/j);A9.append(B(A[4]for A in Z)/j)
	x=AE(B[D]>B[D+1]for B in(S,g)for D in A(C(J)-1));n=[G.log(A)for A in J[:6]];z=[G.log(A)for A in S[:6]];A0,AH=B(n)/C(n),B(z)/C(z);a=-B((A-A0)*(B-AH)for(A,B)in l(n,z))/B((A-A0)**2 for A in n);A1=G.exp(AH+a*A0);AI=L(y(A1/B**a-A)/A for(B,A)in l(J[:6],S[:6]));AJ=A1/D.log2_U_z6(D.OP['lf'],D.OP['lg'])**a;A2=D.log2_U_z6(D.OP['lf'],D.OP['lg']);V=C(J);K=[B(A[14]for A in M[f"{N}{A}"])/C(M[f"{N}{A}"])/2.**A for A in J];As=[B(B[1]*2.**A-B[14]for B in M[f"{N}{A}"])/C(M[f"{N}{A}"])/G.floor(D.TEXC_REL*2.**A)for A in J];A3=D.NC27;A4=[G.log(A)for A in K]if U(K)>0 else[I]*V;W=B(J)/V;o=B(A4)/V;AK=G.exp(o+B((A-W)*(B-o)for(A,B)in l(J,A4))/B((A-W)**2 for A in J)*(A2-W));A6=[G.log(A)for A in J];A7=B(A6)/V;AL=-B((A-A7)*(B-o)for(A,B)in l(A6,A4))/B((A-A7)**2 for A in A6);AM=G.exp(o+AL*A7)/A2**AL;AN=[P/A for A in K];AO=B(AN)/V;At=B((A-W)*(B-AO)for(A,B)in l(J,AN))/B((A-W)**2 for A in J);AP=AO+At*(A2-W);AQ=P/AP if AP>0 else P;p=h(ncols_over_U=[O(A,8)for A in K],surplus_over_texc=[O(A,4)for A in As],max_ratio=O(L(K[A+1]/K[A]for A in A(V-1)),4),pred_ypow=AM,pred_exp=AK,pred_invlin=AQ,cap=A3,cap_over_max_pred=O(A3/L(AM,AK,AQ),3),cap_over_c28=O(A3/K[-1],3));AR=U(K)>0 and p['max_ratio']<P and K[-1]<=D.NC27 and p['cap_over_c28']>=1.15 and p['cap_over_max_pred']>=P;AS=U(A[14]for A in M[f"{N}33"])if f"{N}33"in M else 0;AT=D._primes_upto(16384);q=b=c=0;AU=AV=AW=0;d=r=AX=AY=AZ=I;Au=[D.F_REC_COEFFS[A]for A in(0,2,4,6,8)]
	for F in AT:
		if F in(2,3,19):continue
		c+=1;Q=G.log2(F);d+=Q;s=D._ppow_h([0,1,0,0,0,0],F,F);s[1]=(s[1]-1)%F
		if not A5(s):b+=1;r+=Q;A8=D.H_COEFFS
		else:
			A8=D._pgcd(s,D.H_COEFFS,F);t=C(A8)-1
			if t==3:q+=1;r+=Q
			elif t==6:b+=1;r+=Q
			elif t!=0:raise AssertionError(f"d={t} p={F}")
			else:continue
		e=f=R
		for H in D._roots_mod(A8,F):
			Av=B(D.W_COEFFS[A]*E(H,A,F)for A in A(6))%F;Aa=-((D.U_BN254+1)%F*Av+2)%F
			if not f and(Aa==0 or E(Aa,(F-1)//2,F)==1):f=T
			if not e:
				X=[B(C[A]*E(H,A,F)for A in A(6))%F for C in Au];Ab=[X[0],0,X[1],0,X[2],0,X[3],0,X[4]];Y=D._ppowmod([0,1],F,Ab,F)
				if C(Y)<2:Y+=[0]*(2-C(Y))
				Y[1]=(Y[1]-1)%F
				if C(D._pgcd(Y,Ab,F))>1 or X[0]==0:e=T
			if e and f:break
		if e:AU+=1;AX+=Q
		if f:AV+=1;AY+=Q
		if e or f:AW+=1;AZ+=Q
	Ac=3,13,29,983,11003,405928799;Ad=1
	for Aw in Ac:Ad*=Aw
	Ae=Ad==D.U_BN254 and AE(D._isp(A)and A<1<<30 for A in Ac);Af=q+2*b;Ag=Af/(C(AT)/3.);Ah=(q+b)/k(c);Ai=r/d;Aj=AU/k(c);Ak=AX/d;Al=AV/k(c);Am=AY/d;An=AW/k(c);Ao=AZ/d;Ap=Aj<=D.KH_F_CAP and Ak<=D.KH_F_CAP and Al<=D.KH_G_CAP and Am<=D.KH_G_CAP and An<=D.KH_FG_CAP and Ao<=D.KH_FG_CAP;Aq=1.15;Ax=J==[25,26,27,28,29,30,31,32,33]and i>=3 and AS>=35 and x and v and w and a>1.4 and AI<.15 and AJ<D.NU_SW_CAP/4. and D.NU_SW_CAP/S[-1]>=Aq and D.NU_L_CAP/g[-1]>=Aq and u[-1]<D.K5_CAP and A9[-1]<D.TAB_R_CAP and .97<=Ag<=1.03 and Ah<=D.KH_SPLIT_CAP and Ai<=D.KH_SPLIT_CAP and Ap and Ae and AR;return h(ok=Ax,fixed_instance_deterministic_h3=T,zero_loss_filtsim_ok=w,min_ncols_all44=i,min_ncols_28=AS,scales=J,all4_monotone_20_28=x,all4_monotone_20_27=x,hist_v4_exact_ok=v,inv_log_A=O(A1,3),inv_log_beta=O(a,3),max_rel_fit_err=O(AI,4),pred_nsw_prod=O(AJ,6),nu_sw_cap=D.NU_SW_CAP,cap_over_top_scale=O(D.NU_SW_CAP/S[-1],3),nu_l_cap_over_top_scale=O(D.NU_L_CAP/g[-1],3),k5_v8_top_scale=O(u[-1],4),nu_h_upto_2p14=O(Ag,4),kh_split_frac_2p14=O(Ah,4),kh_log_wt_frac_2p14=O(Ai,4),f_rec_split_2p14=O(Aj,4),f_rec_log_2p14=O(Ak,4),g_rec_split_2p14=O(Al,4),g_rec_log_2p14=O(Am,4),fg_split_2p14=O(An,4),fg_log_2p14=O(Ao,4),fg_dens_ok=Ap,u_ram_all_lt_2p30=Ae,c6_d3_primes_2p14=q,c6_d6_primes_2p14=b,c6_deg1_orbits_2p14=Af,h3_scale=p,h3_scale_ok=AR)
def verify_split_crt_norms_and_mp_rt(seed=20261120):
	import random;from fractions import Fraction as Co;import model_bn254_v6 as F;CA=143,495,663,1701,3023,3551,4485,4557,5055;Au=[(1<<62)-A for A in CA];Aa=[]
	for D in Au:
		Ab=F._roots_mod(F.H_COEFFS,D)
		if C(Ab)!=6:return h(ok=R,err='not_split')
		CB=E(3,-1,D);A1=[[B(F.ZK_NUM[G][A]*E(C,A,D)for A in A(6))*CB%D for G in A(6)]for C in Ab];AJ=[((F.U_BN254+1)*B(F.W_COEFFS[A]*E(C,A,D)for A in A(6))+2)%D for C in Ab];Ac=[[B(F.F_REC_COEFFS[G][A]*E(C,A,D)for A in A(6))%D for G in(0,2,4,6,8)]for C in Ab];Aa.append((D,A1,AJ,Ac))
	Bc=F.ZK_NUM;e=F._mh_int
	def Bd(pv,sc3):
		D=pv;K=[D]
		for Q in A(5):E=D[5];D=-3*E,D[0]+4*E,D[1],D[2]-2*E,D[3]-E,D[4]+2*E;K.append(D)
		B=[[K[A][B]for A in A(6)]for B in A(6)];L=1;G=1
		for C in A(6):
			F=AD((A for A in A(C,6)if B[A][C]!=0),N)
			if F is N:return 0
			if F!=C:B[C],B[F]=B[F],B[C];G=-G
			M=B[C][C]
			for I in A(C+1,6):
				P=B[I][C]
				for J in A(C+1,6):B[I][J]=(M*B[I][J]-P*B[C][J])//L
			L=M
		O=G*B[5][5];assert O%sc3==0;return y(H(O//sc3))
	CC=F.W_COEFFS;CD=F.F_REC_COEFFS;Z=random.Random(seed);Av=0;Aw=Ax=0;CE=3**12;CF=3**48
	for _ in A(20):
		Ad=[Z.randint(-400,400)for A in A(6)];Ae=[Z.randint(-500,500)for A in A(6)];AK=[];Be=[]
		for(D,A1,AJ,Ac)in Aa:
			A2=Ay=1
			for V in A(6):AL=B(Ad[A]*A1[V][A]for A in A(6))%D;q=B(Ae[A]*A1[V][A]for A in A(6))%D;o=AL*AL%D;r=q*q%D;A2=A2*(AJ[V]*o+r)%D;s=o*o%D;t=r*r%D;AM=o*r%D;AN=Ac[V];Ay=Ay*(AN[0]*t*t+AN[1]*AM*t+AN[2]*s*t+AN[3]*s*AM+AN[4]*s*s)%D
			AK.append(A2);Be.append(Ay)
		def Az(rs,cnt):
			A=0;B=1
			for((C,*G),D)in l(Aa[:cnt],rs[:cnt]):F=(D-A)%C*E(B%C,-1,C)%C;A+=F*B;B*=C
			return y(A-B if A>B//2 else A)
		CG=Az(AK,9);CH=Az(Be,9);Bf=[B(Ad[A]*Bc[A][C]for A in A(6))for C in A(6)];Bg=[B(Ae[A]*Bc[A][C]for A in A(6))for C in A(6)];o=e(Bf,Bf);r=e(Bg,Bg);CI=e(CC,o);CJ=[(F.U_BN254+1)*CI[A]+2*o[A]+r[A]for A in A(6)];s=e(o,o);t=e(r,r);AM=e(o,r);CK=e(t,t),e(AM,t),e(s,t),e(s,AM),e(s,s);A_=[0]*6
		for(Af,CL)in X((0,2,4,6,8)):CM=e(CD[CL],CK[Af]);A_=[A_[A]+CM[A]for A in A(6)]
		Bh=Bd(CJ,CE);Bi=Bd(A_,CF)
		if CG!=Bh or CH!=Bi:Av+=1
		Aw=L(Aw,Bh.bit_length());Ax=L(Ax,Bi.bit_length())
	a=1<<64;Ag=0;B0=0
	def B1(R_int,P_int,m,N):
		G=[R_int>>64*A&a-1 for A in A(N)];H=[P_int>>64*A&a-1 for A in A(m)];C=[0]*N
		for D in A(N):
			E=G[D]
			if E:
				for F in A(m):C[(D+F)%N]+=E*H[F]
		B=0
		for I in A(N-1,m-1,-1):B=(B<<64)+C[I]
		return B&(1<<64*(N-m))-1
	for A3 in(2,4,8):
		CN=8;Ah=2*A3+CN;Bj=a**(Ah-1)+(a**A3-1)//(a+1);Bk=a+1;CO=Bj*Bk//a**A3%a**(Ah-A3);CP=B1(Bj,Bk,A3,Ah)
		if not 0<=(CO-CP)%a**(Ah-A3)<A3*a:Ag+=1
	AO=4;AC=2;Ai=AO+4;CQ=1<<64*(AC+Ai)-1
	for Bl in(0,1):
		AE=[a**AC-1-Z.randrange(1<<20)if Bl else Z.randrange(a,a**AC)for A in A(1<<AO)];Bm=a**40-1-Z.randrange(1<<30)if Bl else Z.randrange(1,a**40);AP=[AE[:]]
		for _ in A(AO):B2=AP[-1];AP.append([B2[2*A]*B2[2*A+1]for A in A(C(B2)//2)])
		Bn=AP[-1][0];CR=AC*(1<<AO);B3=[Bm%Bn*a**(CR+Ai)//Bn]
		for V in A(AO,0,-1):
			B4=AC*(1<<V-1);Bo=2*B4+Ai;A4=[]
			for(Af,Aj)in X(B3):A4.append(B1(Aj,AP[V-1][2*Af+1],B4,Bo));A4.append(B1(Aj,AP[V-1][2*Af],B4,Bo))
			B3=A4
		for(Aj,B5)in l(B3,AE):
			if(Aj*B5+CQ>>64*(AC+Ai))%B5==Bm%B5:B0+=1
			else:Ag+=1
	Bp=O(B(G.log2(A)for A in Au),3);A6=F.H_COEFFS;AF=F.W_COEFFS;CS=F.U_BN254;CT=[F.F_REC_COEFFS[A]for A in(0,2,4,6,8)];B6=B7=I
	for D in F._primes_upto(500):
		if D<5 or D==19:continue
		CU=[A for A in A(D)if((((((A6[6]*A+A6[5])*A+A6[4])*A+A6[3])*A+A6[2])*A+A6[1])*A+A6[0])%D==0];Ak=B8=0
		for p in CU:
			AG=[(((((A[5]*p+A[4])*p+A[3])*p+A[2])*p+A[1])*p+A[0])%D for A in CT]
			for x in A(D):
				if((((AG[4]*x+AG[3])*x+AG[2])*x+AG[1])*x+AG[0])%D==0:
					if x==0:Ak+=1
					elif E(x,(D-1)//2,D)==1:Ak+=2
			if AG[4]==0:Ak+=1
			Bq=-((CS+1)*(((((AF[5]*p+AF[4])*p+AF[3])*p+AF[2])*p+AF[1])*p+AF[0])+2)%D
			if Bq==0:B8+=1
			elif E(Bq,(D-1)//2,D)==1:B8+=2
		B6+=(P/(D-1)-Ak*D/k(D*D-1))*G.log2(D);B7+=(P/(D-1)-B8*D/k(D*D-1))*G.log2(D)
	CV=[0 if A%3 else A+1 for A in A(64)];Al=0;B9=0
	for(z,Br)in X(CV):
		CW=1 if Br>=1 else 0;Al=Al<<1|CW
		if Br>0:B9|=1<<63-z
	BA=0;Am=0;c=47;BB=(1<<c)-1;BC=[(Z.randrange(1,500),Z.randint(12,25))for A in A(8)];BD=B(A for(B,A)in BC)
	for f in(8,16,32,64,128,256,512,1024):
		J=2003;Bs=Z.randrange(1,J);An=(J+f-1)//f;CX=f-1<<c;BE=[0]*BD;Bt=[0]*An;u=0
		for(BF,BG)in BC:
			d=BF%J
			for _ in A(BG):
				BE[u]=d;Bt[d//f]+=1;u+=1;d+=Bs
				if d>=J:d-=J
		AQ=[0]*(An+1)
		for AH in A(An):AQ[AH+1]=AQ[AH]+Bt[AH]
		Bu=AQ[:An];Bv=[0]*BD;AR=0;CY=f-1<<c
		for z in A(BD):
			d=BE[z];AH=d//f;AR=AR&~CY|(d&f-1)<<c;Bv[Bu[AH]]=AR;Bu[AH]+=1;AR+=1
			if AR&BB!=z+1:Am+=1
		BH=[]
		for(BF,BG)in BC:
			for x in A(BG):BH.append((BF+x*Bs)%J)
		if BE!=BH:Am+=1
		for A7 in(20,390):
			for K in(0,f-3,J-15,Z.randrange(J)):
				for BI in(1,-1):
					Bw=W()
					for(z,d)in X(BH):
						V=(d-K)*BI%J
						if V<A7:Bw.add((V,z))
					v=W();A8=[]
					if BI==1:
						if K+A7<=J:A8.append((0,K,K+A7))
						else:A8.append((0,K,J));A8.append((J-K,0,K+A7-J))
					elif K+1>=A7:A8.append((0,K-A7+1,K+1))
					else:A8.append((0,0,K+1));A8.append((K+1,J-(A7-K-1),J))
					for(AS,S,T)in A8:
						A9=S//f;AA=(T-1)//f
						for Q in A(A9,AA+1):
							g=Q*f;A0=g+f;Bx=g>=S and A0<=T
							for Y in Bv[AQ[Q]:AQ[Q+1]]:
								if BI==1:
									i=Y;Ao=i>>c;w=i&BB
									if Bx:v.add((AS+(g-S)+Ao,w))
									elif A9!=AA and Q==A9:
										if i>=S-g<<c:v.add((AS+(g-S)+Ao,w))
									elif A9!=AA and Q==AA:
										if i<T-g<<c:v.add((AS+(g-S)+Ao,w))
									else:
										BJ=L(S,g)-g<<c;BK=U(T,A0)-L(S,g)<<c
										if 0<=i-BJ<BK:v.add((AS+(g-S)+Ao,w))
								else:
									AT=Y^CX;CZ=AT>>c;w=AT&BB;Ap=AS+(T-A0)+CZ
									if Bx:v.add((Ap,w))
									elif A9!=AA and Q==AA:
										if AT>=A0-T<<c:v.add((Ap,w))
									elif A9!=AA and Q==A9:
										if AT<A0-S<<c:v.add((Ap,w))
									else:
										BJ=A0-U(T,A0)<<c;BK=U(T,A0)-L(S,g)<<c
										if 0<=AT-BJ<BK:v.add((Ap,w))
					if v!=Bw:BA+=1
	BL=0;By=0;Aq=(1<<47)-1;Bz=(1<<64)-1
	for Ar in(6,7,8,9):
		M=1<<Ar;BM=M-1;Ca=BM<<47
		for J in(M*3+17,M*5+3):
			Cb=(J+M-1)//M;As=180;B_=[0]+[Z.randrange(J)for A in A(As)];BN=[0]*Cb;A4=[0]*(As+1)
			for u in A(1,As+1):d=B_[u];Q=d>>Ar;Y=(d&BM)<<47|u;A4[u]=BN[Q];BN[Q]=Y
			for m in(19,M//2+5,M+11,U(J-1,2*M+37)):
				if m>=J:continue
				for BO in(1,-1):
					for K in(0,M-3,J-1,J-m//2):
						By+=1;C0=W()
						for u in A(1,As+1):
							V=(B_[u]-K)*BO%J
							if V<m:C0.add((V,u))
						BP=W()
						if BO==1:C1=[(K,K+m-1,0)]if K+m<=J else[(K,J-1,0),(0,K+m-1-J,J-K)]
						else:C1=[(K-m+1,K,m-1)]if K>=m-1 else[(0,K,K),(J-(m-1-K),J-1,m-1)]
						for(AB,AU,C2)in C1:
							AV=AB>>Ar;AW=AU>>Ar
							for Q in A(AV,AW+1):
								Y=BN[Q]
								if Y==0:continue
								if BO==1:
									q=C2+(Q*M-AB)
									if AV==AW:S=AB-Q*M;T=AU-Q*M+1;b=3
									elif Q==AV:S=AB-Q*M;T=M;b=1
									elif Q==AW:S=0;T=AU-Q*M+1;b=2
									else:S=0;T=M;b=0
									AX=S<<47;BQ=T<<47;AE=T-S<<47
									while Y:
										if b==0 or b==1 and Y>=AX or b==2 and Y<BQ or b==3 and Y-AX&Bz<AE:BP.add((q+(Y>>47),Y&Aq))
										Y=A4[Y&Aq]
								else:
									q=C2+AB-(Q*M+BM)
									if AV==AW:S=M-(AU-Q*M+1);T=M-(AB-Q*M);b=3
									elif Q==AV:S=0;T=M-(AB-Q*M);b=2
									elif Q==AW:S=M-(AU-Q*M+1);T=M;b=1
									else:S=0;T=M;b=0
									AX=S<<47;BQ=T<<47;AE=T-S<<47
									while Y:
										i=Y^Ca
										if b==0 or b==1 and i>=AX or b==2 and i<BQ or b==3 and i-AX&Bz<AE:BP.add((q+(i>>47),i&Aq))
										Y=A4[i&Aq]
						if BP!=C0:BL+=1
	BR=F._primes_upto(16383)[1:];BS=[A for A in F._primes_upto((1<<17)-1)if A>=16384]if F._P17_G_CACHE is N else F._P17_G_CACHE;BT={}
	def Cc(D):
		if F._P17_G_CACHE is not N:return 1
		I=BT.get(D)
		if I is not N:return I
		if F.U_BN254%D==0:BT[D]=1;return 1
		G=F._ppow_h([0,1,0,0,0,0],D,D);G[1]=(G[1]-1)%D;J=F._pgcd(G,F.H_COEFFS,D);H=0
		if C(J)>1:
			for L in F._roots_mod(J,D):
				K=F.U_BN254*B(F.W_COEFFS[A]*E(L,A,D)for A in A(6))%D
				if K==0 or E(K,(D-1)//2,D)==1:H=1;break
		BT[D]=H;return H
	Cd=[(G.prod(BR[A:A+128]),BR[A:A+128])for A in A(0,C(BR),128)];Ce=[(G.prod(BS[A:A+256]),BS[A:A+256])for A in A(0,C(BS),256)];AY=[]
	for _ in A(200):
		Ad=[Z.randint(-2**15,2**15)for A in A(6)];Ae=[Z.randint(-2**17,2**17)for A in A(6)];AK=[]
		for(D,A1,AJ,Ac)in Aa:
			A2=1
			for V in A(6):AL=B(Ad[A]*A1[V][A]for A in A(6))%D;q=B(Ae[A]*A1[V][A]for A in A(6))%D;A2=A2*(AJ[V]*AL*AL-q*q)%D
			AK.append(A2)
		j=Az(AK,9)
		if j==0:continue
		j>>=(j&-j).bit_length()-1;AZ=0
		for(BU,BV)in Cd:
			if G.gcd(j,BU)>1:
				for D in BV:
					if j%D==0:
						while j%D==0:j//=D;AZ+=1
						AZ+=1
		for(BU,BV)in Ce:
			if G.gcd(j,BU)>1:
				for D in BV:
					if j%D==0 and Cc(D):
						while j%D==0:j//=D;AZ+=1
						AZ+=1
		AY.append(AZ)
	C3=B(AY)/C(AY);Cf=L(AY);BW=0;Cg=0x8000800080008000;Cp=65535;BX=F.rand_below;BY=Z.getrandbits
	for Ch in A(48):
		AI=[[BX(BY,32768)for A in A(128)]for B in A(8)]
		if Ch%3==0:AI[Z.randrange(8)][Z.randrange(128)]|=32768
		BZ=[32768-(3000+BX(BY,600))for A in A(128)];C4=[A+48 for A in BZ];C5=[BX(BY,9)==0 for A in A(8)];Ci=lambda r,i:r[4*i]|r[4*i+1]<<16|r[4*i+2]<<32|r[4*i+3]<<48;C6=0;Ba=0
		for Bb in AI:
			for z in A(32):C6|=Ci(Bb,z)
		Ba+=385;C7=W()
		if C6&Cg:
			for(At,Bb)in X(AI):
				for(Cj,Ck)in X(Bb):
					if Ck&32768:C7.add((At,Cj))
		Cl={(B,C)for B in A(8)for C in A(128)if AI[B][C]>=32768}
		for At in A(8):AI[At]=n(C4 if C5[At]else BZ)
		Ba+=164
		if C7!=Cl or Ba!=549 or A5(AI[A]!=(C4 if C5[A]else BZ)for A in A(8)):BW+=1
	Cm=3.<B6<5. and 1.5<B7<3. and Al==B9 and BA==0 and Am==0 and BL==0 and BW==0 and C3<=16.;C8=8122;C9=16654;Cn=Av==0 and Ag==0 and B0==32 and Cm and Bp>557. and C8<=F.C_NORM_G and C9<=F.C_NORM_F;return h(ok=Cn,split_primes_9=C(Au),prod_bits_9=Bp,crt_norm_samples=20,crt_norm_errs=Av,max_nf_bits=Ax,max_ng_bits=Aw,op_ng_wc=C8,op_nf_wc=C9,cyclic_mp_rt_errs=Ag,srt_5trans_leaves_exact=B0,murphy_af_unram_500=O(B6,4),murphy_ag_unram_500=O(B7,4),subs_adc_occbm_ok=Al==B9,flat_b2_subband_errs=BA,lex_tmp_kta_errs=Am,chained_1pass_b2_tests=By,chained_1pass_b2_errs=BL,scan8_blocks=48,scan8_errs=BW,scan8_ops_per_1024=549,strip_att_n=C(AY),strip_att_mean=O(C3,3),strip_att_max=Cf)
def verify_live_genuine_c6_relation_filter(seed=20261120):
	import random as BN,model_bn254_v6 as g,verify_bn254_v6 as Ao;Az,F=13,28393;AZ=E(Az,10,F);i=F*F;assert g._isp(F)and F==Az**4-Az**2+1 and(AZ*AZ-AZ+1)%F==0;Aa=g.H_COEFFS;BO=[A*Aa[A]for A in A(1,7)];o,AO=Ao._eval_poly_mod,Ao._eval_zk_mod;AP=[[[0]*6 for A in A(6)]for B in A(6)]
	for AF in A(6):AP[0][AF][AF]=1
	BP=0
	for a in A(1,6):
		AP[a][0]=AP[0][a]
		for AF in A(a,6):AP[a][AF]=AP[AF][a]=g._OH_U[BP];BP+=1
	A_=G.sumprod;BQ=[[[AP[A][B][C]for A in A(6)]for C in A(6)]for B in A(6)]
	def Ap(u,v):B=[[A_(u,BQ[B][A])for A in A(6)]for B in A(6)];return[A_(v,[B[A][C]for A in A(6)])for C in A(6)]
	def BR(v):return y(Ao._det_int([[A_(v,BQ[B][A])for A in A(6)]for B in A(6)]))
	CD=[-1,-1,-1,-1,1,-1];CE=[2*A for A in CD];CF=[3,-1,-1,-1,1,-1];BS=(1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1);Aq={};Ar={};B0=W();Ab={}
	def BT(k):
		if k not in Ab:Ab[k]=C(Ab)
		return Ab[k]
	for D in A(5,601):
		if not Ao._is_prime(D)or D in(13,19):continue
		e=[A for A in A(D)if o(Aa,A,D)==0]
		if C(e)in(3,6):
			BU=E(3,-1,D);BV=W();Aq[D]=u(e)
			for f in u(e):
				if f in BV:continue
				p=o(g.SIGMA_NUM,f,D)*BU%D;z=o(g.SIGMA_NUM,p,D)*BU%D
				if C({f,p,z})!=3:continue
				BV.update((f,p,z));BW=o(g.W_COEFFS,f,D);B1=2*BW%D
				if B1 and E(B1,(D-1)//2,D)==1:
					CG=E(B1,-1,D);Z=AD(A for A in A(1,D)if A*A%D==CG);AQ=BT(('tau6',0,D,f,Z))
					for(Ac,(AR,B2))in X(((f,Z),(z,D-Z),(p,Z),(f,D-Z),(z,Z),(p,D-Z))):Ar[0,D,AR,B2]=AQ,Ac
				B3=(BW+4)%D
				if B3 and E(B3,(D-1)//2,D)==1:
					Z=AD(A for A in A(1,D)if A*A%D==B3);AQ=BT(('tau6',1,D,f,Z))
					for(Ac,(AR,B2))in X(((f,Z),(z,D-Z),(p,Z),(f,D-Z),(z,Z),(p,D-Z))):Ar[1,D,AR,B2]=AQ,Ac
		elif C(e)==0:
			if g._ppow_h([0,1,0,0,0,0],D**3,D)==[0,1,0,0,0,0]:B0.add(D)
	BX=u(n(Aq.keys())+n(B0));CH=W(BX)
	def BY(n):
		while n%2==0:n//=2
		while n%3==0:n//=3
		B={}
		for A in BX:
			if A*A>n:break
			if n%A==0:
				C=0
				while n%A==0:n//=A;C+=1
				B[A]=C
		if n>1:
			if n in CH:B[n]=B.get(n,0)+1
			else:return
		return B
	CI=g._roots_mod(Aa,F);BZ=E(3,-1,F)
	def CJ(s):return(s-o(Aa,s,i)*E(o(BO,s,i),-1,i))%i
	Ba=[];Bb=W()
	for f in CI:
		if f in Bb:continue
		p=o(g.SIGMA_NUM,f,F)*BZ%F;z=o(g.SIGMA_NUM,p,F)*BZ%F;Bb.update((f,p,z));Ba.append([CJ(A)for A in(f,p,z)])
	def Bc(u,v,c,md):return(u[0]*v[0]+c*u[1]*v[1])%md,(u[0]*v[1]+u[1]*v[0])%md
	def CK(u,e,c,md):
		B=1,0;A=u
		while e>0:
			if e&1:B=Bc(B,A,c,md)
			A=Bc(A,A,c,md);e>>=1
		return B
	As=[]
	for Ad in Ba:
		Bd=o(g.W_COEFFS,Ad[0],i);Be=E(2*Bd%i,-1,i);Bf=(Bd+4)%i;CL=F-1 if E(Be%F,(F-1)//2,F)==1 else i-1;CM=F-1 if E(Bf%F,(F-1)//2,F)==1 else i-1
		if not As:As.append((Ad,Be,CL))
		As.append((Ad,Bf,CM))
	AG=[]
	for a in A(6):
		b=[0]*6;b[a]=1;AG.append(Q(b))
		for AF in A(a+1,6):
			for CN in(1,-1):b=[0]*6;b[a]=1;b[AF]=CN;AG.append(Q(b))
	CO=BN.Random(seed)
	for _ in A(300):
		b=Q(CO.choice((-1,0,0,0,1))for A in A(6))
		if A5(b):AG.append(b)
	AG=n(h.fromkeys(AG));Y=[];B4=[];Bg=W();Bh=0;CP=E(AZ,2,F)
	for AS in AG:
		A6=Ap(AS,AS);CQ=Ap(CE,A6)
		for AT in AG:
			if AS==AT:continue
			v=Ap(AT,AT);Bi=BR([CQ[A]-v[A]for A in A(6)])
			if Bi<=1:continue
			Bj=BY(Bi)
			if Bj is N:continue
			CR=Ap(CF,v);Bk=BR([A6[A]-CR[A]for A in A(6)])
			if Bk<=1:continue
			Bl=BY(Bk)
			if Bl is N:continue
			AH={};Ae=T;Bm=0
			for(At,CS)in((0,Bj),(1,Bl)):
				Bn=1 if At==0 else-1
				for(D,AU)in CS.items():
					if D in B0:continue
					Bo=0
					for Af in Aq[D]:
						Bp=AO(AS,Af,D);Bq=AO(AT,Af,D)
						if Bq==0:
							if Bp==0:Ae=R;break
							continue
						Z=Bp*E(Bq,-1,D)%D
						if(At,D,Af,Z)in Ar:
							b=1
							if AU>1:
								m=D**AU;AI=Af;AV=Z
								for _ in A(AU):AI=(AI-o(Aa,AI,m)*E(o(BO,AI,m),-1,m))%m
								Br=o(g.W_COEFFS,AI,m);CT=E(2*Br%m,-1,m)if At==0 else(Br+4)%m
								for _ in A(AU):AV=(AV-(AV*AV-CT)*E(2*AV,-1,m))%m
								Bs=(AO(AS,AI,m)-AO(AT,AI,m)*AV)%m;b=0
								while b<AU and Bs%D==0:b+=1;Bs//=D
							AQ,Ac=Ar[At,D,Af,Z];CU,CV=BS[Ac];CW,CX=AH.get(AQ,(0,0));AH[AQ]=CW+Bn*b*CU,CX+Bn*b*CV;Bo+=b;Bm+=b
					if not Ae:break
					if C(Aq[D])==6 and Bo!=AU:Ae=R;break
				if not Ae:break
			if not Ae:continue
			AH={B:A for(B,A)in AH.items()if A!=(0,0)}
			if C(AH)>=2:
				Bt=Q(u(AH.items()))
				if Bt not in Bg:
					Bg.add(Bt);Y.append(AH);Bh+=Bm;Bu=[]
					for(Ad,CY,CZ)in As:
						AW=0;Ag=1
						for AR in Ad:Ca=CK((AO(AS,AR,i),-AO(AT,AR,i)%i),CZ,CY,i);AW=(AW+Ag*(Ca[1]//F))%F;Ag=Ag*CP%F
						Bu.append(AW)
					B4.append(Bu)
			if C(Y)>=160:break
		if C(Y)>=160:break
	A7=lambda a,b:(a+b*AZ)%F;Ah=u({B for A in Y for B in A});Cb={B:A for(A,B)in X(Ah)};AJ=C(Ah);Au=AJ+3;c=[]
	for(q,Cc)in l(Y,B4):
		B5=[0]*Au
		for(J,Cd)in q.items():B5[Cb[J]]=A7(*Cd)
		for(Ce,Cf)in X(Cc):B5[AJ+Ce]=Cf
		c.append(B5)
	A0=0;B6=[]
	for Ai in A(Au):
		B7=AD((A for A in A(A0,C(c))if c[A][Ai]!=0),N)
		if B7 is N:continue
		c[A0],c[B7]=c[B7],c[A0];Cg=E(c[A0][Ai],-1,F);c[A0]=[A*Cg%F for A in c[A0]]
		for a in A(C(c)):
			if a!=A0 and c[a][Ai]:Ch=c[a][Ai];c[a]=[(A-Ch*B)%F for(A,B)in l(c[a],c[A0])]
		B6.append(Ai);A0+=1
	Bv=[A for A in A(Au)if A not in B6];B8=C(Bv);Av=[0]*Au
	if B8==1:
		Bw=Bv[0];Av[Bw]=1
		for(a,Ci)in X(B6):Av[Ci]=-c[a][Bw]%F
	AX={Ah[A]:Av[A]for A in A(AJ)};Cj=Av[AJ:];AY={C:-B(B4[C][A]*Cj[A]for A in A(3))%F for C in A(C(Y))};Bx=B(1 for(A,C)in X(Y)if B(A7(*B)*AX[A]for(A,B)in C.items())%F!=AY[A]);B9=C(Y);j={}
	for(M,q)in X(Y):
		for J in q:j.setdefault(J,W()).add(M)
	A1=W(A(B9));AK=[A for(A,B)in j.items()if C(B)==1]
	while AK:
		J=AK.pop();e=[A for A in j.get(J,())if A in A1]
		if C(e)==1:
			M=e[0];A1.remove(M)
			for K in Y[M]:
				j[K].discard(M)
				if C(j[K])==1:AK.append(K)
	Aw={A for(A,B)in j.items()if C(B)>=2};BA=[];Ck=U(C(A1),H(1.2*C(Aw))+4)
	for M in u(A1,key=lambda i:C(Y[i]),reverse=T):
		if C(A1)<=Ck:break
		if AE(C(j[A])>=2 for A in Y[M]):
			A1.remove(M)
			for J in Y[M]:j[J].discard(M)
			BB=[A for A in Y[M]if C(j[A])==1]
			while BB:
				J=BB.pop()
				if C(j[J])==1:
					S=AD(iter(j[J]))
					if AE(C(j[A])>=2 for A in Y[S]if A!=J):
						A1.remove(S);BA.append((J,S,h(Y[S])))
						for K in Y[S]:
							j[K].discard(S)
							if C(j[K])==1:BB.append(K)
	BC={B for A in A1 for B in Y[A]};By={A for(A,B,B)in BA};Bz=C(Aw-(BC|By));BD={A:AX[A]for A in BC};Ax=0
	for(J,M,B_)in BM(BA):
		Ay=A7(*B_[J])
		if Ay==0:Ax+=1;continue
		BE=B(A7(*B)*BD[A]for(A,B)in B_.items()if A!=J)%F;BD[J]=(AY[M]-BE)*E(Ay,-1,F)%F
		if BD[J]!=AX[J]:Ax+=1
	V={A:h(Y[A])for A in A1};A2={}
	for(M,q)in V.items():
		for J in q:A2.setdefault(J,W()).add(M)
	Cl=W(BC);BF=[];C0=0;BG=0
	for J in u(n(A2.keys()),key=lambda cc:C(A2[cc])):
		e=n(A2.get(J,()))
		if C(e)!=2:continue
		d,S=e
		if d not in V or S not in V:continue
		A3,r=V[d][J]
		if A3*A3+A3*r+r*r!=1:continue
		Aj,AL=A3+r,-r;A6,v=V[S][J];A8,s=Aj*A6-AL*v,Aj*v+AL*A6+AL*v;BH={}
		for(K,(A9,t))in V[d].items():
			if K==J:continue
			Ak,Al=A8*A9-s*t,A8*t+s*A9+s*t;AA,AB=V[S].get(K,(0,0));w,x=AA-Ak,AB-Al
			if(AA,AB)==(0,0):BH[K]=1
			elif(w,x)==(0,0):BH[K]=-1
		if A5(C(A2.get(A,()))-1+BH.get(A,0)<=0 for A in V[d]if A!=J):continue
		BF.append((J,h(V[d]),AY[d]))
		for(K,(A9,t))in V[d].items():
			Ak,Al=A8*A9-s*t,A8*t+s*A9+s*t;AA,AB=V[S].get(K,(0,0));w,x=AA-Ak,AB-Al
			if w==0 and x==0:V[S].pop(K,N);A2[K].discard(S)
			else:V[S][K]=w,x;A2.setdefault(K,W()).add(S)
		Cm=B(A7(B,C)*AX[A]for(A,(B,C))in V[S].items())%F;C1=(AY[S]-A7(A8,s)*AY[d])%F
		if Cm!=C1:BG+=1
		AY[S]=C1;V.pop(d);C0+=1
		for K in n(A2):A2[K].discard(d)
	BI={B for A in V.values()for B in A};C2=C(Cl-(BI|{A for(A,B,B)in BF}));BJ={A:AX[A]for A in BI};BK=0
	for(Am,C3,Cn)in BM(BF):
		Ay=A7(*C3[Am]);BE=B(A7(*B)*BJ[A]for(A,B)in C3.items()if A!=Am)%F;BJ[Am]=(Cn-BE)*E(Ay,-1,F)%F
		if BJ[Am]!=AX[Am]:BK+=1
	C4=B(C(A)for A in V.values());Co=B(1 for C in V.values()for(A,B)in C.values()if A*A+A*B+B*B==1)
	def Cp(a,b):return U(y(a+A)+y(b-A)+y(A)for A in(0,-a,b))
	def C5(rmap):
		A=0;B=I
		for D in rmap.values():
			for(E,F)in D.values():A+=1;C=Cp(E,F);B+=(C*g.C_UNIT_5 if C<=3 else g.C_M4_TG if C==4 else g.C_SCALE_TG)if g.TG_CSR_ON else(C*g.C_UNIT_5 if C<=4 else g.C_GEN_1)
		return B/L(1,A)
	C6=C5(V);Cq={B:A for(A,B)in Ab.items()};C7=[P/Cq[A][2]for A in Ah];Cr=B(C7);C8=[];AW=I
	for Ag in C7:AW+=Ag/Cr;C8.append(AW)
	import bisect;C9=[];CA=[];CB=[]
	for Cs in A(4):
		CC=BN.Random(seed+100+Cs);A4=[]
		for q in Y:
			An={}
			for _ in A(C(q)):
				BL=Ah[U(AJ-1,bisect.bisect_left(C8,CC.random()))];Ct,Cu=BS[CC.randrange(6)];AA,AB=An.get(BL,(0,0));w,x=AA+Ct,AB+Cu
				if w==0 and x==0:An.pop(BL,N)
				else:An[BL]=w,x
			if C(An)>=2:A4.append(An)
		AC={};AM=W(A(C(A4)))
		for(M,q)in X(A4):
			for J in q:AC.setdefault(J,W()).add(M)
		AK=[A for(A,B)in AC.items()if C(B)==1]
		while AK:
			J=AK.pop();e=[A for A in AC.get(J,())if A in AM]
			if C(e)==1:
				M=e[0];AM.remove(M)
				for K in A4[M]:
					AC[K].discard(M)
					if C(AC[K])==1:AK.append(K)
		Cv={A for(A,B)in AC.items()if C(B)>=2};Cw=U(C(AM),H(1.2*C(Cv))+4)
		for M in u(AM,key=lambda i:C(A4[i]),reverse=T):
			if C(AM)<=Cw:break
			if AE(C(AC[A])>=2 for A in A4[M]):
				AM.remove(M)
				for J in A4[M]:AC[J].discard(M)
		k={A:h(A4[A])for A in AM};AN={}
		for(M,q)in k.items():
			for J in q:AN.setdefault(J,W()).add(M)
		for J in u(n(AN.keys()),key=lambda cc:C(AN[cc])):
			e=n(AN.get(J,()))
			if C(e)!=2:continue
			d,S=e
			if d not in k or S not in k:continue
			A3,r=k[d][J]
			if A3*A3+A3*r+r*r!=1:continue
			Aj,AL=A3+r,-r;A6,v=k[S][J];A8,s=Aj*A6-AL*v,Aj*v+AL*A6+AL*v
			for(K,(A9,t))in k[d].items():
				Ak,Al=A8*A9-s*t,A8*t+s*A9+s*t;AA,AB=k[S].get(K,(0,0));w,x=AA-Ak,AB-Al
				if w==0 and x==0:k[S].pop(K,N);AN[K].discard(S)
				else:k[S][K]=w,x;AN.setdefault(K,W()).add(S)
			k.pop(d)
			for K in A4[d]:AN.get(K,W()).discard(d)
		Cx=B(C(A)for A in k.values());Cy=B(1 for C in k.values()for(A,B)in C.values()if A*A+A*B+B*B==1);C9.append(C(k));CA.append(Cy/L(1,Cx));CB.append(C5(k))
	Cz=B(C9)/4.;C_=B(CA)/4.;D0=B(CB)/4.;D1=B9>=150 and AJ>=25 and B8==1 and Bx==0 and Bz==0 and C2==0 and Ax==0 and BK==0 and BG==0 and C(V)>=C(BI)and C6<=g.K5_CAP;return h(ok=D1,synthetic_incidences=R,zero_nonsplit_inert_aggregation=T,unplanted_f13p12_r28393_chi_kernel=T,unplanted_nullity=B8,unplanted_rel_errs=Bx,genuine_c6_rels=B9,pure_tau6_orbit_cols=AJ,sm_chi_cols=3,post_peel_cols=C(Aw),active_tau6_orbits=C(Aw),tau6_unit_hits=Bh,repurged_cols=C(By),post_peel_cols_lost=Bz,post_merge_cols_lost=C2,repurge_backsub_errors=Ax,merge_backsub_errors=BK,z6_unit_merges=C0,final_rows=C(V),final_avg_w=O(C4/L(1,C(V)),2),unit_entry_frac=O(Co/L(1,C4),4),gen_k5_v4=O(C6,4),syn_matched_final_rows=O(Cz,2),syn_matched_unit_frac=O(C_,4),syn_matched_k5_v4=O(D0,4),kernel_errors=BG)
import functools as A2,math as G,random;from math import ceil,floor,log,log2
@A2.lru_cache(N)
def psurv_iv_tab(u_max=45.,m=512):
	B=G.nextafter;K=H(ceil(u_max*m))+2;b=B(P/m,G.inf);c=B(P/m,I);O=[P]*(m+1);R=[P]*(m+1);J=32;V=[];T=[];d=[I]*(K+1);W=[I]*(K+1)
	def e(bi):
		F=bi*J;C=D=I
		for E in A(F+J-1,F-1,-1):C=B(C+O[E],G.inf);D=B(D+R[E],I);d[E]=C;W[E]=D
		V.append(C);T.append(D)
	for n in A(m//J):e(n)
	U=O[m];S=R[m]
	for D in A(m+1,K+1):
		if D<=2*m:f=P-log(D/m);F=B(B(f,G.inf),G.inf);E=L(I,B(B(f,I),I))
		else:
			M=D//J;N=(D-m)//J
			if D==M*J:g=G.fsum(V[N:M]);h=G.fsum(T[N+1:M])+W[D-m+1]
			else:g=U+d[D-m]+G.fsum(V[N+1:M]);i=D-m+1;h=S+G.fsum(T[N+1:M])if i==(N+1)*J else S+W[i]+G.fsum(T[N+1:M])
			F=g/D;E=h/(D-1);F=B(F,G.inf,steps=16);E=B(E,I,steps=16);E=L(I,E)
		O.append(F);R.append(E)
		if(D+1)%J==0:e((D+1)//J-1);U=S=I
		else:U=B(U+F,G.inf);S=B(S+E,I)
	j=[I]*K;l=[I]*K;X=[P]*(K+1);Y=[P]*(K+1)
	for C in A(m,K):
		F=m/k(C)if C<2*m else X[C+1-m]*m/k(C);E=m/k(C+1)if C<2*m else Y[C-m]*m/k(C+1)
		for o in A(4):F=B(F,G.inf);E=B(E,I)
		j[C]=F;l[C]=L(I,E);Z=X[C]+b*F;a=Y[C]+c*E
		for o in A(4):Z=B(Z,G.inf);a=B(a,I)
		X[C+1]=Z;Y[C+1]=a
	return m,b,c,Q(O),Q(R),Q(j),Q(l),Q(O[::-1]),Q(R[::-1])
@A2.lru_cache(N)
def psurv_iv(m_bits,B,T,mesh=512,hi=False):
	Z=m_bits
	if T<I:return I if hi else(I,I)
	if Z<=T:return P if hi else(P,P)
	V=Z/B;g=T/B;h=L(45.,ceil(V)+2.);A,a,i,b,j,W,c,d,k=psurv_iv_tab(h,mesh);F=H(floor(V*A));R=U(V,g);J=C(b);X=b[F];K=G.nextafter
	if hi:
		if R<=P:return U(P,X)
		M=H(ceil(R*A));D=F-1 if F-1<M else M;E=I
		if D>A:E+=G.sumprod(d[J-F+A:J-F+D],W[A:D])
		if M>(D if D>A else A):E+=G.fsum(W[L(A,D):M])
		E=K(E,G.inf,steps=8);return U(P,K(X+K(a*E,G.inf),G.inf))
	N=H(ceil(V*A));e=j[N]if N<J else I
	if R<=P:return U(P,e),U(P,X)
	M=H(ceil(R*A));Y=H(floor(R*A));f=G.sumprod;D=F-1 if F-1<M else M;E=I
	if D>A:E+=f(d[J-F+A:J-F+D],W[A:D])
	if M>(D if D>A else A):E+=G.fsum(W[L(A,D):M])
	O=A if N-A<J else N-J+1;Q=N if N<Y else Y;S=I
	if Q>O:S+=f(k[J-1-N+O:J-1-N+Q],c[O:Q])
	if Y>(Q if Q>O else O):S+=G.fsum(c[L(O,Q):Y])
	E=K(E,G.inf,steps=8);S=K(S,I,steps=8);return U(P,L(I,K(e+K(i*L(I,S),I),I))),U(P,K(X+K(a*E,G.inf),G.inf))
def psurv512(m_bits,B,T,mesh=512):return psurv_iv(m_bits,B,T,mesh,True)
def verify_v43_descent(D,M,segs):
	Ao='add';b=segs;import re as s;BP=b.get('desc_zero16',-1);BR=b.get('desc_scan8_u8',-1);BS=b.get('desc_sieve_hit8',-1);BT=b.get('mont5_cios_prologue',-1);BU=b.get('mont5_cios_round',-1);BV=b.get('mont5_cios_epilogue',-1);BW=b.get('mont2_cios',-1);BX=b.get('bingcd_gen_loop',-1);BY=b.get('modinv_gen_loop',-1);Ap=BT+5*BU+BV;Cd=b.get('cios_gen_mul_inner',-1);Ce=b.get('cios_gen_red_inner',-1);Aq=D.MONT5;Ar=25.;d=3*Aq+5*Ar;y=2*Aq+3*Ar;g=5e1;AP=M.P_BN254-2;BZ=(4+(AP.bit_length()-1)+(AP.bit_count()-1))*Aq+2*Ar;Ba=254*(3*d+4*y+10*g)+254*(12*d+4*y+10*g)+BZ+3*d+y;Bb=8*d+15*g;As=3*Bb+d+30*g;Cf=12*d+3*y+15*g+BZ;Cg=4*Bb+d+Cf+10*g;Bc=M.P_BN254**4-M.P_BN254**2+1;AQ=Bc//M.R_BN254;Ch=AQ.bit_length()-1+(AQ.bit_count()-1);Bd=65*(2*As+6*d+6*y+20*g)+67*(As+12*d+4*y+20*g)+((Ch+4)*As+Cg+2e5);Ci=AP.bit_length()==254 and AP.bit_count()==110 and Bc%M.R_BN254==0 and AQ.bit_length()==761 and AQ.bit_count()==389 and Ba<=5422256. and Ba<=M.G2_OUTPUT_BOUND and Bd<=40297005. and Bd<=2e4*2.**11;At=BP==34 and BR==43 and BS==34 and BT==18 and BU==48 and BV==21 and Ap==279 and Ap+7<=D.MONT5 and BW==47 and BX==49 and BY==91 and Cd==11 and Ce==11 and BP/1024.<=D.ZERO and BR/256.<=D.SCAN and BS/8.+M.C_LAT_APPLY<=D.SIEVE_HIT and Ci;Cj=Path(__file__).resolve().parent/'kernels_v32.s';Ck=Cc.ko(Cj).read().splitlines();Au=[];Av=R;AR=[];Aw=[];AS=[];Ax=[];AT=[];AU=[];Be={};Bf={};Bg={};Bh={};W=N;AV=0;Ay=[]
	for Cl in Ck:
		J=Cl.split('//',1)[0].strip()
		if not J:continue
		if J.startswith('.macro MONT5_ROUND'):Av=T;continue
		if Av:
			if J.startswith('.endm'):Av=R
			else:Au.append(J)
			continue
		if J=='seg_mont5_cios:':W='m5';continue
		if J=='seg_mont2_cios:':W='m2';continue
		if J=='seg_bingcd_gen:':W='bg';continue
		if J=='seg_cios_gen:':W='cg';continue
		if J=='seg_modinv_gen:':W='mi';continue
		if J=='seg_desc_sieve_hit8:':W='sh';continue
		if W=='m5':
			if J.startswith('.rept '):AV=H(J.split()[1]);Ay=[];continue
			if J=='.endr':
				for z in A(AV):
					for Bi in Ay:AR.extend(Au if Bi==BQ else[Bi])
				AV=0;continue
			if AV:Ay.append(J);continue
			if J.endswith(v)or J.startswith('.'):continue
			AR.extend(Au if J==BQ else[J])
			if J==w:W=N
		elif W=='m2':
			if J.endswith(v)or J.startswith('.'):continue
			Aw.append(J)
			if J==w:W=N
		elif W=='bg':
			if J.endswith(v):Be[J[:-1]]=C(AS);continue
			if J.startswith('.'):continue
			AS.append(J)
			if J==w:W=N
		elif W=='cg':
			if J.endswith(v):Bf[J[:-1]]=C(Ax);continue
			if J.startswith('.'):continue
			Ax.append(J)
			if J==w:W=N
		elif W=='mi':
			if J.endswith(v):Bg[J[:-1]]=C(AT);continue
			if J.startswith('.'):continue
			AT.append(J)
			if J==w:W=N
		elif W=='sh':
			if J.endswith(v):Bh[J[:-1]]=C(AU);continue
			if J.startswith('.'):continue
			AU.append(J)
			if J==w:W=N
	F=(1<<64)-1
	def Q(s):s=s.strip().rstrip(r);return 32 if s=='xzr'else 31 if s=='sp'else H(s[1:])
	Az={};Cm={'mul':26,'umulh':27,'orr':28,Ao:29,'sub':30,'adds':31,'adcs':32,'adc':33,'subs':34,'sbcs':35,'csel':36};Bj={'b':1,'b.ne':2,'b.lo':3,'b.hs':4,'b.pl':5};Bk={Ao:13,'sub':14,'lsr':15,'lsl':16,'subs':17}
	def Cn(prog,labels):
		P='str';R='stp';S='tbz';T='cbz';G='#';I=labels;J=id(prog)
		if J in Az:return Az[J]
		D=[]
		for U in prog:
			B,Z,C=U.partition(' ');C=C.strip()
			if B==w:D.append((0,0,0,0,0))
			elif B in Bj:D.append((Bj[B],I[C],0,0,0))
			elif B in(T,'cbnz'):K,L=C.split(r);D.append((6 if B==T else 7,Q(K),I[L.strip()],0,0))
			elif B in(S,'tbnz'):K,W,L=C.split(r);D.append((8 if B==S else 9,Q(K),H(W.strip().lstrip(G)),I[L.strip()],0))
			elif B=='cmp':E,F=C.split(r);D.append((10,Q(E),Q(F),0,0))
			elif B=='mov':E,F=C.split(r);M=F.strip();D.append((11,Q(E),H(M.lstrip(G)),0,0)if M.startswith(G)else(12,Q(E),Q(M),0,0))
			elif B=='ldadd':A=s.match('(\\w+),\\s*(\\w+),\\s*\\[(\\w+)\\]$',C);D.append((37,Q(A.group(1)),Q(A.group(2)),Q(A.group(3)),0))
			elif B=='ld64b':A=s.match('(\\w+),\\s*\\[(\\w+)\\]$',C);D.append((39,Q(A.group(1)),Q(A.group(2)),0,0))
			elif B==Ao and'lsl'in C:A=s.match('(\\w+),\\s*(\\w+),\\s*(\\w+),\\s*lsl\\s*#(\\d+)$',C);D.append((38,Q(A.group(1)),Q(A.group(2)),Q(A.group(3)),H(A.group(4))))
			elif B in Bk and G in C:E,F,X=C.split(r);D.append((Bk[B],Q(E),Q(F),H(X.strip().lstrip(G)),0))
			elif B in(R,'ldp'):A=s.match('(\\w+),\\s*(\\w+),\\s*\\[(\\w+),\\s*#(\\d+)\\]$',C);D.append((18 if B==R else 19,Q(A.group(1)),Q(A.group(2)),Q(A.group(3)),H(A.group(4))))
			elif B in(P,'ldr'):
				O=20 if B==P else 23;A=s.match('(\\w+),\\s*\\[(\\w+),\\s*(\\w+)(?:,\\s*lsl\\s*#(\\d+))?\\]$',C)
				if A:D.append((O,Q(A.group(1)),Q(A.group(2)),Q(A.group(3)),H(A.group(4)or 0)))
				else:
					A=s.match('(\\w+),\\s*\\[(\\w+)\\],\\s*#(\\d+)$',C)
					if A:D.append((O+1,Q(A.group(1)),Q(A.group(2)),H(A.group(3)),0))
					else:A=s.match('(\\w+),\\s*\\[(\\w+)(?:,\\s*#(\\d+))?\\]$',C);D.append((O+2,Q(A.group(1)),Q(A.group(2)),H(A.group(3)or 0),0))
			else:
				E,F,Y=[A.strip()for A in C.split(r)[:3]];V=Cm.get(B)
				if V is N:raise ValueError(f"unsupported op: {U}")
				D.append((V,Q(E),Q(F),Q(Y),0))
		Az[J]=D;return D
	def A0(prog,x_init,mem,labels=N,max_ops=2000000):
		I=mem;S=Cn(prog,labels or{});A=n(x_init)+[0];K=M=N=L=P=0
		while P<max_ops:
			B,C,D,E,O=S[L];L+=1;P+=1
			if B>=20:
				if B>=29:
					if B==31:G=A[D]+A[E];K=G>>64;M=H(G&F==0);N=G>>63&1;A[C]=G&F;A[32]=0
					elif B==32:G=A[D]+A[E]+K;K=G>>64;M=H(G&F==0);N=G>>63&1;A[C]=G&F;A[32]=0
					elif B==34:G=A[D]+(A[E]^F)+1;K=G>>64;M=H(G&F==0);N=G>>63&1;A[C]=G&F;A[32]=0
					elif B==35:G=A[D]+(A[E]^F)+K;K=G>>64;M=H(G&F==0);N=G>>63&1;A[C]=G&F;A[32]=0
					elif B==33:A[C]=A[D]+A[E]+K&F;A[32]=0
					elif B==29:A[C]=A[D]+A[E]&F;A[32]=0
					elif B==30:A[C]=A[D]-A[E]&F;A[32]=0
					elif B==36:A[C]=A[D]if K==1 else A[E];A[32]=0
					elif B==37:Q=I[A[E]];I[A[E]]=Q+A[C]&F;A[D]=Q;A[32]=0
					elif B==39:
						J=A[D]
						for R in range(8):A[C+R]=I[J+8*R]
						A[32]=0
					elif B==38:A[C]=A[D]+(A[E]<<O)&F;A[32]=0
				elif B==26:A[C]=A[D]*A[E]&F;A[32]=0
				elif B==27:A[C]=A[D]*A[E]>>64&F;A[32]=0
				elif B==25:A[C]=I[A[D]+E];A[32]=0
				elif B==22:I[A[D]+E]=A[C]
				elif B==23:A[C]=I[A[D]+(A[E]<<O)];A[32]=0
				elif B==20:I[A[D]+(A[E]<<O)]=A[C]
				elif B==24:J=A[D];A[C]=I[J];A[D]=J+E&F;A[32]=0
				elif B==21:J=A[D];I[J]=A[C];A[D]=J+E&F;A[32]=0
				elif B==28:A[C]=A[D]|A[E];A[32]=0
			elif B>=10:
				if B==12:A[C]=A[D];A[32]=0
				elif B==13:A[C]=A[D]+E&F;A[32]=0
				elif B==14:A[C]=A[D]-E&F;A[32]=0
				elif B==15:A[C]=A[D]>>E&F;A[32]=0
				elif B==16:A[C]=A[D]<<E&F;A[32]=0
				elif B==17:G=A[D]+(E^F)+1;K=G>>64;M=H(G&F==0);N=G>>63&1;A[C]=G&F;A[32]=0
				elif B==10:G=A[C]+(A[D]^F)+1;K=G>>64;M=H(G&F==0);N=G>>63&1
				elif B==11:A[C]=D&F;A[32]=0
				elif B==18:J=A[E]+O;I[J]=A[C];I[J+8]=A[D]
				elif B==19:J=A[E]+O;A[C]=I[J];A[D]=I[J+8];A[32]=0
			elif B==0:return A[:32],P
			elif B==1:L=C
			elif B==2:
				if not M:L=C
			elif B==3:
				if not K:L=C
			elif B==4:
				if K:L=C
			elif B==5:
				if not N:L=C
			elif B==6:
				if A[C]==0:L=D
			elif B==7:
				if A[C]!=0:L=D
			elif B==8:
				if not A[C]>>D&1:L=E
			elif B==9:
				if A[C]>>D&1:L=E
		raise RuntimeError('max_ops exceeded')
	V=random.Random(20261143);Bl=C(AR)==279;Bm=C(Aw)==47;Bn=C(AS)==49;Bo=C(AT)==BY;Bp=T
	for Z in A(32):
		K=V.getrandbits(318)|1<<318|1;Co=-E(K,-1,1<<64)&F;Bq=K-1 if Z==0 else V.randrange(K);AW=K-1 if Z==0 else V.randrange(K);A4={};A6,A7,A8,Br,Bs=4096,8192,12288,16384,32768
		for S in A(5):A4[A6+8*S]=Bq>>64*S&F;A4[A7+8*S]=AW>>64*S&F;A4[Br+8*S]=K>>64*S&F
		e=[0]*32;e[5],e[6],e[7],e[8],e[9],e[31]=A6,A7,Co,A8,Br,Bs
		for Bt in A(19,28):e[Bt]=0xdeadbeef0000+Bt
		Bu,Cp=A0(AR,e,A4);Cq=B(A4[A8+8*A]<<64*A for A in A(5))
		if Cp!=279 or Cq!=Bq*AW*E(1<<320,-1,K)%K or Bu[31]!=Bs or A5(Bu[A]!=e[A]for A in A(19,28)):Bl=R
		f=(1<<128)-1 if Z==0 else(1<<127)+1 if Z==1 else V.getrandbits(126)|1<<126|1;Cr=-E(f,-1,1<<64)&F;A_=f-1 if Z==0 else V.randrange(f);B0=f-1 if Z==0 else V.randrange(f);i=[0]*32;i[0],i[1],i[2],i[3],i[4],i[5],i[6]=A_&F,A_>>64&F,B0&F,B0>>64&F,f&F,f>>64&F,Cr;Bv,Cs=A0(Aw,i,{})
		if Cs!=47 or Bv[0]|Bv[1]<<64!=A_*B0*E(1<<128,-1,f)%f:Bm=R
	for Y in(2,5,6,8,12,20):
		j=64*Y;Ct=H(D.lehmer_gcd_ir(j))
		for Z in A(3):
			t=V.getrandbits(j)|1;AX=0 if Z==0 else t if Z==1 else V.getrandbits(j)
			if Z==2:
				AY=V.getrandbits(U(60,j//2))|1;t=t//AY*AY;AX=AX//AY*AY
				if t&1==0:t|=1
			A1={};A9,AA=4096,12288
			for S in A(Y):A1[A9+8*S]=t>>64*S&F;A1[AA+8*S]=AX>>64*S&F
			AZ=[0]*32;AZ[0],AZ[1],AZ[2]=A9,AA,Y;Cu,Cv=A0(AS,AZ,A1,Be);Cw=B(A1[Cu[0]+8*A]<<64*A for A in A(Y))
			if Cw!=G.gcd(t,AX)or Cv>Ct:Bn=R
	for Y in(6,8,12,20):
		B1=64*Y;Cx=H(D.mul_L(Y))
		for Z in A(4):
			m=V.getrandbits(B1-2)|1<<B1-2|1;Cy=-E(m,-1,1<<64)&F;Bw=m-1 if Z==0 else V.randrange(m);Bx=m-1 if Z==0 else V.randrange(m);AB={};A6,A7,AC,Cz,A8=4096,12288,20480,28672,36864
			for S in A(Y):AB[A6+8*S]=Bw>>64*S&F;AB[A7+8*S]=Bx>>64*S&F;AB[AC+8*S]=m>>64*S&F
			o=[0]*32;o[0],o[1],o[2],o[3],o[4],o[5],o[6]=A6,A7,AC,Cz,Y,Cy,A8;z,C_=A0(Ax,o,AB,Bf);B2=B(AB[A8+8*A]<<64*A for A in A(Y))
			if B2!=Bw*Bx*E(1<<B1,-1,m)%m or C_>Cx:Bp=R
	for Y in(2,5,6,8,12,20):
		j=64*Y;D0=H(D.modinv_ir(j))
		for Z in(0,2)if Y==20 else(0,1,2):
			a=V.getrandbits(j-1)|1<<j-1|1;u=V.randrange(1,a)if Z<2 else V.randrange(1,a//3)*3%a or 3
			if Z==2 and a%3!=0:a=a//3*3;a=a if a&1 else a+3
			if u>=a:u%=a
			if u==0:u=1
			p={};A9,AA,By,Bz,AC=4096,12288,20480,28672,36864
			for S in A(Y):p[A9+8*S]=a>>64*S&F;p[AA+8*S]=u>>64*S&F;p[By+8*S]=0;p[Bz+8*S]=1 if S==0 else 0;p[AC+8*S]=a>>64*S&F
			x=[0]*32;x[0],x[1],x[2],x[3],x[4],x[5]=A9,AA,Y,By,Bz,AC;B_,D1=A0(AT,x,p,Bg);B2=B(p[B_[0]+8*A]<<64*A for A in A(Y));D2=B(p[B_[3]+8*A]<<64*A for A in A(Y));C0=G.gcd(u,a)
			if B2!=C0 or D1>D0 or C0==1 and D2*u%a!=1:Bo=R
	C1=C(AU)==35;AD,B3,AF,C2=1<<20,2<<20,24,8
	for AG in A(-1,8):
		A2={};C3=[3735879680+17*A+V.randrange(1<<20)for A in A(8)];Aa=[262144+A*32768|(16384 if A==AG else 0)for A in A(8)]
		for Ab in A(8):A2[AD+Ab*AF]=Aa[Ab];A2[B3+Ab*C2]=C3[Ab]
		AH=[0]*32;AH[1],AH[2],AH[5],AH[26]=8,AD,B3,AF;C4,C5=A0(AU,AH,A2,Bh);C6=8 if AG<0 else AG+1;C1&=(C5==35 and C4[2]==AD+8*AF and C4[5]==B3+8*C2 if AG<0 else C5==4*AG+6)and all(A2[AD+A*AF]==Aa[A]+8 and A2[Aa[A]]==C3[A]for A in A(C6))and all(A2[AD+A*AF]==Aa[A]for A in A(C6,8))
	At=At and Bl and Bm and Bn and Bo and Bp and C1;D3=BX;B4=M.load_data()['descent'];D4=B4['plan59'];D5={H(A):B for(A,B)in B4['cells'].items()};D6=L(A[1]for A in D.QBINS);D7=L(A[2]for A in D.QBINS);B5=B6=AI=B7=I
	for(C7,C8,C9,z,z,z,z,D8,z)in D4:CA=log2(D5[D8]);CB=(C8+CA)/12.;B5=L(B5,D.DF*CB+D6-(C7 if C9=='f'else I));B6=L(B6,12.*CB+D.LOG2U6+D7-(C7 if C9=='g'else I));AI=L(AI,k(C8));B7=L(B7,CA)
	B8=L(ceil(B5),ceil(B6),ceil(B4['boot_dp']['ng_hi']));CC=L(B8,2560);Ac=ceil(CC/6e1)+1;D9=Ac/8.*(M.C_NORM_G+M.C_NORM_F)+6e1*Ac*Ac;DA=309*(ceil(CC/64.)*5+10);CD=D.mul_L(L(4,ceil(AI/64.)));DB=Ac>=44 and D9<D.NORMS and DA<D.TDIV and 64.*AI*CD<D.PRIME and 6.*AI*45.*CD<D.IDEAL and B7<=82.;B9=T;CE=P
	for A1 in A(400,1900,100):
		DC,BA=psurv_iv(A1,59.,5e2,512)
		if not(I<=DC<=BA<=P and BA<=CE+1e-15):B9=R
		CE=BA
	CF=V.randrange(1<<592,1<<593)|1;CG=V.randrange(1<<591,1<<592)|1;K=CF*CG
	def q(A,B):
		D=[0]*(C(A)+C(B)-1)
		for(F,E)in X(A):
			if E:
				for(G,H)in X(B):D[F+G]+=E*H
		return[A%K for A in D]
	def BB(arr,w,p,inv=R):
		B=C(arr);Q=E(w,-1,p)if inv else w;R=B.bit_length()-1;D=[arr[H(f"{A:0{R}b}"[::-1],2)]%p for A in A(B)];I=1
		while I<B:
			K=I;I<<=1;S=E(Q,B//I,p);G=1;M=[]
			for U in A(K):M.append((G,(G<<64)//p));G=G*S%p
			for L in A(0,B,I):
				for J in A(K):G,T=M[J];N=D[L+J];O=D[L+J+K];P=(O*G-(O*T>>64)*p&F)%p;D[L+J]=(N+P)%p;D[L+J+K]=(N-P)%p
		return[A*E(B,-1,p)%p for A in D]if inv else D
	CH=[V.randrange(K)for A in A(16)];CI=[V.randrange(K)for A in A(16)];AJ=ceil((2*K.bit_length()+5)/64.);BC=32*AJ;BD=1<<ceil(log2(BC));Ad,AK,AL=M.NTT3_PRIMES
	def CJ(P):
		B=[0]*BD
		for(D,E)in X(P):
			C=E%K;G=D*AJ
			for H in A(AJ):B[G+H]=C&F;C>>=64
		return B
	DD,DE=CJ(CH),CJ(CI);DF=E(Ad,-1,AK);DG=E(Ad*AK%AL,-1,AL);Ae=[]
	for c in M.NTT3_PRIMES:
		Af=2
		while E(Af,(c-1)//2,c)==1 or E(Af,(c-1)//3,c)==1:Af+=1
		BE=E(Af,(c-1)//BD,c);DH,DI=BB(DD,BE,c),BB(DE,BE,c);Ae.append(BB([DH[A]*DI[A]%c for A in A(BD)],BE,c,T))
	CK=[0]*BC;BF=0
	for Ag in A(BC):CL,DJ,DK=Ae[0][Ag],Ae[1][Ag],Ae[2][Ag];CM=CL+(DJ-CL)%AK*DF%AK*Ad;CN=CM+(DK-CM%AL)%AL*DG%AL*Ad*AK+BF;CK[Ag]=CN&F;BF=CN>>64
	CO=[]
	for DL in A(31):
		BG=0
		for DM in A(AJ-1,-1,-1):BG=BG<<64|CK[DL*AJ+DM]
		CO.append(BG%K)
	CP=BF==0 and CO==q(CH,CI)
	def CQ():
		while T:
			A=V.randrange(1,K)
			if G.gcd(A,K)==1:return A
	DN=[V.randrange(1,K)for A in A(32)];DO=[CQ()for A in A(32)];DP=[V.randrange(1,K)for A in A(32)];DQ=[CQ()for A in A(32)];Ah=DO+DQ;Ai=[Ah[0]];AM=0
	for BH in Ah[1:]:Ai.append(Ai[-1]*BH%K);AM+=1
	Aj=E(Ai[-1],-1,K);Ak=[0]*64
	for BI in A(63,0,-1):Ak[BI]=Aj*Ai[BI-1]%K;Aj=Aj*Ah[BI]%K;AM+=2
	Ak[0]=Aj;CR=[A*B%K for(A,B)in l(DN,Ak[:32])];CS=[A*B%K for(A,B)in l(DP,Ak[32:])];AM+=64;BJ=[1];A3=n(Ah);A3[3]=A3[3]*CF%K;A3[47]=A3[47]*CG%K;AN=[A3[0]]
	for BH in A3[1:]:AN.append(AN[-1]*BH%K)
	Al,BK,CT=0,63,0
	while Al<BK:
		BL=(Al+BK)//2;CT+=1
		if G.gcd(AN[BL],K)>1:BK=BL
		else:Al=BL+1
	DR=G.gcd(AN[-1],K)==K and CT<=6 and 1<G.gcd(AN[Al],K)<K
	for AW in CR:BJ=q(BJ,[-AW%K,1])
	def BM(pts):
		A=pts
		if C(A)==1:return[-A[0]%K,1],N,N,1
		B=C(A)//2;D=BM(A[:B]);E=BM(A[B:]);return q(D[0],E[0]),D,E,C(A)
	CU=BM(CS);CV=CU[0];DS=[(BJ[A]-CV[A])%K for A in A(32)];DT=CV[::-1];Am=[1];BN=1
	while BN<32:An=U(2*BN,32);CW=q(DT[:An],Am)[:An];CX=[-A%K for A in CW];CX[0]=(2-CW[0])%K;Am=q(Am,CX)[:An];BN=An
	DU=q(DS[::-1],Am)[:32]
	def BO(Mc,nd):
		D,A,B,C=nd
		if A is N:return[Mc[0]%K]
		return BO(q(Mc,B[0][::-1])[B[3]:C],A)+BO(q(Mc,A[0][::-1])[A[3]:C],B)
	CY=DR and AM==253 and AM<=256 and AE(B==G.prod((A-B)%K for B in CR)%K for(A,B)in l(CS,BO(DU,CU)));AO=L(D._stage_ops(A,A,A)[3]for A in D.WHEELS);CZ=ceil(L(B8,1225)/64.);DV=ceil((2*L(B8,1225)+20)/64.);Ca=1<<ceil(log2(2*(AO+1)*DV));Cb=6*Ca*8+4*AO*CZ*8*4+4*AO*CZ*8;DW=AO==46080 and AE(D._stage_ops(C,E,A)[3]<=AO for(B,C,E,A,B)in D._ECM_BEST_C.values()if A>0);DX=At and DB and B9 and CP and CY and DW and Ca<1<<54 and Cb<1<<30;return h(ok=DX,cios5=Ap,mont2=BW,bingcd_gen=D3,psurv_iv_ok=B9,kron_ntt3_ok=CP,bls_mpe_ok=CY,ecm_ram_mib=O(Cb/(1<<20),2))
def verify_h5c_omitted_incidence():
	p='pred_g1';import model_bn254_v6 as r
	def c(B):
		C=[1]*(B+1);C[0]=C[1]=0
		for A in j(2,int(B**.5)+1):
			if C[A]:C[A*A:B+1:A]=[0]*D(C[A*A:B+1:A])
		return[A for(A,B)in A1(C)if B]
	s=54.4/59.;AG=int(V(s*590));d=lambda u,a_=AG:J(r.rho(u-(A/1e1+.1)/59.)/r.rho(u)*G.log((A/1e1+.1)/(A/1e1))for A in j(a_,590));e=[]
	for B in(128,256):
		K=c(B);AH=[A>=B**s for A in K]
		for AI in(16,18,20):
			Q=1<<AI;f=[(0,1,0)];g=u=0
			while f:
				N,v,w=f.pop()
				if v>Q>>1:g+=1;u+=w
				for L in j(N,D(K)):
					x=v*K[L]
					if x>Q:break
					f.append((L,x,w+AH[L]))
			y=u/g;z=d(G.log(Q)/G.log(B));e.append({'N':Q,'B':B,'n_smooth':g,'obs':V(y,5),p:V(z,5),'ratio':V(y/z,4)})
	B,C=1009,540;K=c(B);AJ=set(K)
	def R(n):
		n=t(n);C=[]
		for A in K:
			if A*A>n:break
			while n%A==0:C.append(A);n//=A
		if n>1:
			if n<=B and n in AJ:C.append(n)
			else:return
		return C
	S=lambda s,a,b,fs:{(s,A,-1 if b%A==0 else a*o(b,-1,A)%A)for A in fs};M=[S('f',B,A,C)|S('g',B,A,D)for A in j(1,23)for B in j(-44,45)if G.gcd(t(B),A)==1 for C in(R(B*B+5*A*A),)if C is not q for D in(R(3*B*B+7*A*A),)if D is not q];F=list(j(D(M)))
	while 1:
		h={}
		for AK in F:
			for A0 in M[AK]:h[A0]=h.get(A0,0)+1
		A2={A for(A,B)in h.items()if B<=1};A3=[A for A in F if not M[A]&A2]
		if not A2 or D(A3)==D(F):break
		F=A3
	A4=set().union(*(M[A]for A in F));AW=set(A4);AX=1
	while AX:
		AX=0
		for AY in M:
			AZ=AY-AW
			if D(AZ)==1:AW.update(AZ);AX=1
	A5=lambda a,p:o(a,(p+1)//4,p)if p%4==3 else next(A for A in j(1,p)if(A*A-a)%p==0)
	def A6(s,c2,c0):
		B=[]
		for A in K:
			if A==2:B+=[(s,2,A)for(A,B)in((1,c2+c0),(0,c0),(-1,c2))if B%2==0]
			elif c2%A==0:B.append((s,A,-1))
			else:
				C=-c0*o(c2,-1,A)%A
				if C==0:B.append((s,A,0))
				elif o(C,(A-1)//2,A)==1:D=A5(C,A);B+=[(s,A,D),(s,A,(A-D)%A)]
		return B
	A7=A6('f',1,5);A8=A6('g',3,7);T={A for A in A7 if A not in A4};U={A for A in A8 if A not in A4};W=[A for A in A7 if A[1]>=C];X=[A for A in A8 if A[1]>=C];AL=J(A in T for A in W)/D(W);AM=J(A in U for A in X)/D(X);Wl=[A for A in A7 if A[1]<C];Xl=[A for A in A8 if A[1]<C]
	def AN(u0,u1,v0,v1):
		A=v1;B=v0;C=u1;D=u0
		while 1:
			E=D*D+C*C;F=B*B+A*A
			if F<E:D,C,B,A=B,A,D,C;E,F=F,E
			G=V((D*B+C*A)/E)
			if not G:return D,C,B,A
			B-=G*D;A-=G*C
	AO=[A for A in c(15000)if A>B and o(-5%A,(A-1)//2,A)==1][:500];A9=int(V(G.log(C)/G.log(B)*590));Y=[];AA=[];AB=[];AC=[];Uc=Ur=Uo=0
	for Z in AO:
		AP,AQ,AR,AS=AN(Z,0,A5(-5%Z,Z),1);i=0;uf=0
		for O in j(1,30):
			if i:break
			for N in j(-O,O+1):
				for L in j(-O,O+1):
					if max(t(N),t(L))!=O:continue
					E=N*AP+L*AR;A=N*AQ+L*AS
					if A<=0 or G.gcd(t(E),A)!=1:continue
					k=(E*E+5*A*A)//Z;a=R(k)if k>0 else q;AD=3*E*E+7*A*A;b=R(AD)if a is not q else q
					if b is q:continue
					AT=S('f',E,A,a);AU=S('g',E,A,b)
					if not uf:
						uf=1;bc=J(A[1]<C and A in T for A in AT)+J(A[1]<C and A in U for A in AU);br=J(A[1]<C and A not in AW for A in AT|AU);Uc+=bc==0;Ur+=br==0;Uo+=br
					if any(A[1]<C and A in T for A in AT)or any(A[1]<C and A in U for A in AU):continue
					AA.append(J(A>=C for A in a)+J(A>=C for A in b));Y.append(J(B>=C and('f',B,-1 if A%B==0 else E*o(A,-1,B)%B)in T for B in a)+J(B>=C and('g',B,-1 if A%B==0 else E*o(A,-1,B)%B)in U for B in b));AE=d(G.log(max(2,k))/G.log(B),A9);AF=d(G.log(max(2,AD))/G.log(B),A9);AB.append(AE+AF);AC.append(AL*AE+AM*AF);i=1;break
				if i:break
	H=D(Y);I=J(Y)/H;l=G.sqrt(J((A-I)**2 for A in Y)/(H*(H-1)));m=J(AA)/H;P=J(AB)/H;n=J(AC)/H;AV=all(A['ratio']<1. for A in e)and D(F)<D(M)and D(AW)>D(A4)and Uc>=470 and Ur==500 and H==500 and I>0 and I+3*l<=P and m<P and I+3*l<=n;return{'ok':AV,'g_hi_one_enforced':True,'exact_smooth_6regimes':e,'mini_real_peel':{'preproc_rels':D(M),'peeled_rels':D(F),'purged_rows':D(M)-D(F),'core_ideals':D(A4),'backsub_ideals':D(AW),'omit_lo_core_f':f"{J(A in T for A in Wl)}/{D(Wl)}",'omit_lo_core_g':f"{J(A in U for A in Xl)}/{D(Xl)}",'omit_lo_backsub_f':f"{J(A not in AW for A in Wl)}/{D(Wl)}",'omit_lo_backsub_g':f"{J(A not in AW for A in Xl)}/{D(Xl)}",'unfilt_lo_core_accept':f"{Uc}/{H}",'unfilt_lo_backsub_accept':f"{Ur}/{H}",'unfilt_lo_backsub_omit_mean':V(Uo/H,5),'omit_hi_f':f"{J(A in T for A in W)}/{D(W)}",'omit_hi_g':f"{J(A in U for A in X)}/{D(X)}",'q_tested':H,'obs_omit_mean':V(I,4),'obs_omit_3se_ub':V(I+3*l,4),'obs_all_mean':V(m,4),'pred_peel':V(n,4),p:V(P,4),'ratio_omit_to_g1':V(I/P,4),'ratio_all_to_g1':V(m/P,4),'ratio_omit_to_peel':V(I/n,4)}}