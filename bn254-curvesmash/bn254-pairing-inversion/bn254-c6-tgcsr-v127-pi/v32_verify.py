_C='desc_scan8_u8';_B='ld64b';_A='#';AD=enumerate;A5=float;A4=bytearray;At=sorted;t=bytes;k=len;AM=list;Q=int;V=abs;DY='kernels_v32.s';_p='//@seg ';AF='//@end';_n='adcs';B_='adc';C0='xzr';_k='mul';A6='b.lo';C4='ldp';BI='stp';DZ='t4_geom';C5='.rept ';AG='sieve_sf';AN='large_geo';_c=AF;C6='str';C7='delta_b1_apply_tail';C8='delta_b1_copy_tail';C9='tbz';CA='staddb';CB='lsr';CC=C4;CD='bstep';CE='sv_sf_sum_350';CF='sv_rg_sum_350';BJ='b.hs';BK='add';BL='cmp';BM='ldr';BN='get_rg_bin';BO='get_sf_bin';BP='lg';BQ='p_min';Ag='init8_u8';Ah='x16_bfi_copy';Ai='delta_b1_apply';Aj='delta_b1_copy';Ak='ret';Al='sub';A3='x16_nobfi_pos';AU='scan8_u8';y=' ';j=':';import operator as A8,itertools as A9;AR='emit8_step3';AS='emit8_step2';AT='emit8_step1';AO='wheel_skip2_stub';AP='wheel_disp4';Da='c_tail_z6';Db='hensel_div8_inner';Dc='hensel_div8_outer';Dd='reg_bingcd8_u_even';De='reg_bingcd8_v_odd_lt';Df='reg_bingcd8_v_odd_ge';Dg='reg_bingcd8_v_odd_chk';Dh='reg_bingcd8_io';Di='srt_odd_norm8_shift';Dj='srt_odd_norm8_mid';Dk='srt_odd_norm8_find';Dl='cios8_csel_init';Dm='cios8_csub_loop';Dn='cios8_csub_init';Do='cios8_outer_post';Dp='cios8_inner_red';Dq='cios8_outer_mid';Dr='cios8_inner_mul';Ds='cios8_outer_pre';Dt='cios8_setup';AA='//@seg';Du='get_rg';Dv='get_sf_s0';AV='sv_sf_ref_350';AW='sv_rg_ref_350';Dw=_p;l='ex_g_bits';e='trunc_g_bits';d='ex_f_bits';Y='trunc_f_bits';s='small';r='sieve_geo';AZ='emit8_last';CG='reg_bingcd8_done_v';CH='reg_bingcd8_done_u';CI='reg_bingcd8_v_even';CJ='reg_bingcd8_u_odd_lt';CK='reg_bingcd8_u_odd_ge';CL='inv64_odd';CM='cios8_csel_loop';An=A6;B0='x0';AX='.endr';Ao='x16_nobfi_bnd2';Ap='x16_nobfi_bnd1_lo';Aq='x16_nobfi_bnd1_hi';o=ValueError;h=zip;c=At;Ar='reg_bingcd8_u_odd_chk';AH='//';AI='ok';AY='x22';AJ=_c;AK=A3;As=AM;AL=all;X=tuple;A1=any;n=min;g=dict;f=AD;b=True;a=1.;Z=A5;U=',';T=False;P=.0;J=sum;K=pow;I=None;H=max;G=round;F=Q;D=k;C=range;import math as A2,random,re,stor_bound as A7;from fractions import Fraction as Fr;from math import log,log2,exp,sqrt,ceil,floor;from pathlib import Path;W=A2.log(2.);q=log2(3.);E=(1<<64)-1;O=.325;A=29.5;L=2.48;AQ=8e1;i={}
def get_ret2d_u8(M,pmin=24,B=61.5,odd=2,scale=O,bstep=a,dstep=.5,sl_step=.25,max_bits=488):
	u=max_bits;l=odd;K=sl_step;U=pmin;O=dstep;N=scale;A=bstep;m=U,B,l,N,A,O,K,u
	if m in i:return i[m]
	d=u;o,AD=-4e1,4e1;D=ceil(d/A);Q=F(G(o/O));q=F(G(AD/O));E=q-Q+1;v=.04;S=M.Retention(B,B,prime_min=1<<U,explicit_bits=14,step=A,max_bits=d,tilt=v,odd=l);L=M.Retention(Z(d),B,prime_min=1<<U,explicit_bits=14,step=A,max_bits=d+1,tilt=.005,odd=l)
	def w(tilt_v,is_sf):
		A1=tilt_v;r=is_sf;f=[g()for A in C(D+1)];i=P;AO=F(floor(N*U+.5));AP=F(ceil(N*B+.5))+1;A3=c(set([Z(U),Z(B)]+[(A-.5)/N for A in C(AO,AP+1)if U<(A-.5)/N<B]))
		for(l,s)in h(A3[:-1],A3[1:]):
			A4=F(floor(N*.5*(l+s)+.5));A5=H(4,F(ceil((s-l)/.05)));t=(s-l)/A5
			for AQ in C(A5):
				m=l+(AQ+.5)*t;S=G(m/A)
				if S>D:continue
				A6=S*A-A4/N;u=ceil(A6/O)if r else floor(A6/O);A7=exp(A1*S*A)*t/m;i+=A7;AA=f[S];AA[u]=AA.get(u,P)+A7
				for M in C(2,5):
					AB=M*S
					if AB>D:break
					j=exp(M*A1*S*A-(M-1)*W*m)*t/(M*m)
					if j<=1e-25:break
					o=f[AB]
					if r:AC=-a if M%2==0 else a;i+=AC*j;AD=H(Q,n(q,M*u));o[AD]=o.get(AD,P)+AC*j
					else:
						i+=j
						for v in C(1,M+1):AR=A2.comb(M,v)*(a if v%2==1 else-a);AE=H(Q,n(q,floor((M*S*A-v*A4/N)/O)));o[AE]=o.get(AE,P)+AR*j
		AF=[(A,H(V(A*B)for B in f[A].values()),X((C,A*B,V(A*B))for(C,B)in f[A].items()))for A in C(1,D+1)if f[A]];k=[[P]*E for A in C(D+1)];k[0][-Q]=exp(-i);AG=[(-Q,-Q)]+[(E,-1)]*D;w=[P]*(D+1);w[0]=k[0][-Q];AS,AH,AI,p,x=A8.add,A8.mul,A9.repeat,map,V
		for T in C(AF[0][0],D+1):
			R=k[T];AT=a/T;K=E;L=-1;AJ=1e-17*T
			for(AK,AU,AV)in AF:
				if AK>T:break
				y=T-AK;AL=w[y]
				if AL*AU<AJ:continue
				z=k[y];Y,b=AG[y]
				if Y>b:continue
				for(I,A0,AW)in AV:
					if AL*AW<AJ:continue
					d=Y if Y+I>=0 else-I;e=b if b+I<E else E-1-I
					if d<=e:
						R[d+I:e+1+I]=p(AS,R[d+I:e+1+I],p(AH,z[d:e+1],AI(A0)))
						if d+I<K:K=d+I
						if e+I>L:L=e+I
					if not r and Y+I<0:
						AM=J(z[Y:n(b+1,-I)])
						if AM:
							R[0]+=A0*AM;K=0
							if 0>L:L=0
					if b+I>=E:
						AN=J(z[H(Y,E-I):b+1])
						if AN:
							R[E-1]+=A0*AN
							if E-1<K:K=E-1
							L=E-1
			if K<=L:
				R[K:L+1]=p(AH,R[K:L+1],AI(AT));w[T]=H(p(x,R[K:L+1]))
				while K<=L and x(R[K])<1e-26:K+=1
				while L>=K and x(R[L])<1e-26:L-=1
				AG[T]=K,L
		return k,i
	x,AE=w(v,b);y,AM=w(.005,T);AF=exp(AE-S.normalizers[r]);AH=S.co(s);z=L.co(s);AI=L.co(AN);A0=[P]*(D+1);e=D
	while e>0 and z[e]<1e-22:e-=1
	for(A1,R)in f(AI):
		if R>1e-22:
			for A3 in C(n(D-A1,e)+1):A0[A1+A3]+=R*z[A3]
	A4=[[P]*E for A in C(D+1)];A5=[[P]*E for A in C(D+1)]
	for j in C(D+1):
		Y=P
		for(p,R)in f(x[j]):Y+=R;A4[j][p]=Y
		Y=P
		for(p,R)in f(y[j]):Y+=R;A5[j][p]=Y
	t=.5/N+.016+.5*A;AJ=S.denominator;A6=L.denominator;A7={};AA={};AB={};k={}
	def AK(n_int,sl_c):
		N=n_int;D=F(floor(sl_c/K))
		if D<0:return P
		R=N,D;B=A7.get(R)
		if B is not I:return B
		J=G(N/A);S=D*K-t;V=n(J,ceil((S-o)/A)+1);T=P
		for L in C(H(0,V+1)):
			U=AH[L]
			if U>1e-22:
				M=floor((S-L*A)/O)-Q
				if M>=0:T+=U*A4[J-L][M if M<E else E-1]
		B=H(P,n(a,T*AF/AJ[J]));A7[R]=B;return B
	def AL(n_int,sl_c):
		R=n_int;S=F(ceil(sl_c/K));D=R,S;U=AA.get(D)
		if U is not I:return U,AB[D]
		B=G(R/A)
		if B not in k:k[B]=L.two(B,B,0,I,T)/A6[B]
		V=S*K+t;Z=n(B,ceil((V-o)/A)+1);W=P
		for M in C(H(0,Z+1)):
			X=A0[M]
			if X>1e-22:
				N=floor((V-M*A)/O)-Q
				if N>=0:W+=X*A5[B-M][N if N<E else E-1]
		J=W/A6[B];Y=k[B]if k[B]<J else J;AA[D]=J;AB[D]=Y;return J,Y
	AC=g(get_rg=AK,get_sf_s0=AL,ret_1d_rg=S,ret_1d_sf=L,scale=N,bstep=A,dstep=O,sl_step=K,m_margin=t,sv_rg_sum_350=J(x[n(D,G(350/A))]),sv_rg_ref_350=S.co(AG)[n(D,G(350/A))],sv_sf_sum_350=J(y[n(D,G(350/A))]),sv_sf_ref_350=L.co(r)[n(D,G(350/A))]);i[m]=AC;return AC
AB={}
def get_ret2d_exact_w(M,pmin=24,B=61.5,odd=2,scale=O,bstep=.5,max_bits=488):
	o=max_bits;d=odd;Q=pmin;K=scale;A=bstep;e=Q,B,d,K,A,o
	if e in AB:return AB[e]
	R=o;D=ceil(R/A);E=ceil(H(F(floor(K*(Q+A*.01)+.5))/(Q+A*.01)for A in C(F((B-Q)*100)+1))*(R+2))+2;U=M.Retention(B,B,prime_min=1<<Q,explicit_bits=14,step=A,max_bits=R,tilt=.04,odd=d);N=M.Retention(Z(R),B,prime_min=1<<Q,explicit_bits=14,step=A,max_bits=R+1,tilt=.005,odd=d)
	def p(tv,sf):
		U=[{}for A in C(D+1)];g=P;AB=c(set([Z(Q),Z(B)]+[(A-.5)/K for A in C(F(floor(K*Q+.5)),F(ceil(K*B+.5))+2)if Q<(A-.5)/K<B]))
		for(s,v)in h(AB[:-1],AB[1:]):
			t=F(floor(K*.5*(s+v)+.5));AC=H(4,F(ceil((v-s)/.05)));w=(v-s)/AC
			for AJ in C(AC):
				u=s+(AJ+.5)*w;d=G(u/A)
				if d>D:continue
				AD=exp(tv*d*A)*w/u;g+=AD;U[d][t]=U[d].get(t,P)+AD
				for S in C(2,5):
					i=S*d
					if i>D:break
					j=exp(S*tv*d*A-(S-1)*W*u)*w/(S*u)
					if j<=1e-25:break
					if sf:AE=-a if S%2==0 else a;g+=AE*j;l=n(E,S*t);U[i][l]=U[i].get(l,P)+AE*j
					else:
						g+=j
						for x in C(1,S+1):l=n(E,x*t);U[i][l]=U[i].get(l,P)+A2.comb(S,x)*(a if x%2==1 else-a)*j
		AF={}
		for y in C(1,D+1):
			for(I,N)in U[y].items():
				if N!=P:AF.setdefault(I,[]).append((y,y*N))
		z=[]
		for(I,N)in c(AF.items()):
			N.sort();m=0;AG=k(N)
			while m<AG:
				O=m
				while O+1<AG and N[O+1][0]-N[O][0]<=2:O+=1
				o,T=N[m][0],N[O][0];e=[P]*(T-o+1)
				for(AK,AL)in N[m:O+1]:e[T-AK]=AL
				z.append((I,o,T,e,H(V(A)for A in e)));m=O+1
		A0=[[P]*(E+1)for A in C(D+1)];p=[[P]*(D+1)for A in C(E+1)];A1=exp(-g);A0[0][0]=A1;p[0][0]=A1;A3=[E+1]*(D+1);A4=[-1]*(D+1);A5=[P]*(D+1);A3[0]=0;A4[0]=0;A5[0]=A1;AM,AN,AH,A6=A8.mul,A9.repeat,map,V;AI=A2.sumprod;AO=n(A[1]for A in z)
		for L in C(AO,D+1):
			R=A0[L];AP=a/L;J,M=E+1,-1;AQ=1e-17*L
			for(I,o,T,e,AR)in z:
				if o>L:continue
				X=L-T if L>=T else 0;f=L-o+1
				if H(A5[X:f])*AR<AQ:continue
				Y=n(A3[X:f]);q=H(A4[X:f])
				if Y>q:continue
				A7=e if L>=T else e[T-L:];r=q if q+I<=E else E-I
				if Y<=r:
					if f-X==1:
						AS=A7[0]
						for b in C(Y,r+1):R[b+I]+=AS*p[b][X]
					else:
						for b in C(Y,r+1):R[b+I]+=AI(A7,p[b][X:f])
					if Y+I<J:J=Y+I
					if r+I>M:M=r+I
				if q+I>E:
					AA=P
					for b in C(H(Y,E+1-I),q+1):AA+=AI(A7,p[b][X:f])
					if AA:R[E]+=AA;J=n(J,E);M=E
			if J<=M:
				R[J:M+1]=AH(AM,R[J:M+1],AN(AP));A5[L]=H(AH(A6,R[J:M+1]))
				for O in C(J,M+1):p[O][L]=R[O]
				while J<=M and A6(R[J])<1e-26:J+=1
				while M>=J and A6(R[M])<1e-26:M-=1
				A3[L]=J;A4[L]=M
		return A0,g
	q,AF=p(.04,b);t,AU=p(.005,T);u=exp(AF-U.normalizers[r]);AH=U.co(s);v=N.co(s);AI=N.co(AN);w=[P]*(D+1);X=D
	while X>0 and v[X]<1e-22:X-=1
	for(x,y)in f(AI):
		if y>1e-22:
			for z in C(n(D-x,X)+1):w[x+z]+=y*v[z]
	A0=A9.accumulate;AJ=[AM(A0(A[::-1]))[::-1]+[P]for A in q];AK=[AM(A0(A[::-1]))[::-1]+[P]for A in t];A1,i=U.denominator,N.denominator;A3=[[I]*(D+1)for A in C(E+1)];A4,A5,O={},{},{};L,S,A6,AL=G((R-4)/A),G(10/A),G(20/A),.02+.5*A;j=A2.sumprod;A7=[AM(A)for A in h(*AJ)];AO=[AM(A)for A in h(*AK)];AA=[A if A>1e-22 else P for A in AH[:D+1]][::-1];AP=[A if A>1e-22 else P for A in w[:D+1]][::-1];AC={};AD=1./A
	def AQ(ki,th):
		B=ki
		if th<=0:return a
		if th>E:return P
		C=A3[th];A=C[B]
		if A is not I:return A
		A=j(AA[D-B:],A7[th][:B+1])*u/A1[B];A=P if A<P else a if A>a else A;C[B]=A;return A
	def l(ki,th):
		B=th;A=ki
		if B<=0:
			if A not in O:O[A]=N.two(A,A,0,I,T)/i[A]
			return a,O[A]
		if B>E:return P,P
		F=A4.get((A,B))
		if F is not I:return F,A5[A,B]
		if A not in O:O[A]=N.two(A,A,0,I,T)/i[A]
		C=j(AP[D-A:],AO[B][:A+1])/i[A];G=O[A]if O[A]<C else C;A4[A,B]=C;A5[A,B]=G;return C,G
	def m(T0,sl,hw,eb=.02):
		A=sl;G=T0,A,hw,eb;B=AC.get(G)
		if B is not I:return B
		D,E=T0-hw-eb,T0+hw+eb;C,H=F(floor(K*(D-A)+.5)),F(floor(K*(E-A)+.5));B=((D,E,C),)if C==H else((D,A+(C+.5)/K,C),(A+(C+.5)/K,E,H));AC[G]=B;return B
	def AR(T0,sl,L0,hw=.25,eb=.02):
		N=eb+.5*A;M=a
		for(Q,R,K)in m(T0,sl,hw,eb):
			if K<=0:continue
			if K>E:return P
			G=F(floor((Q-N-L0)*AD));H=F(ceil((R+N-L0)*AD))
			if G<S:G=S
			elif G>L:G=L
			if H<S:H=S
			elif H>L:H=L
			O=A3[K]
			for J in C(G,H+1):
				B=O[J]
				if B is I:B=j(AA[D-J:],A7[K][:J+1])*u/A1[J];B=P if B<P else a if B>a else B;O[J]=B
				if B<M:M=B
		return M
	def AS(T0,sl,L0,hw=.25,eb=.02):
		E=eb+.5*A;B=D=P
		for(G,I,J)in m(T0,sl,hw,eb):
			for K in C(n(L,H(S,F(floor((G-E-L0)/A)))),n(L,H(S,F(ceil((I+E-L0)/A))))+1):M,N=l(K,J);B=H(B,M);D=H(D,N)
		return B,D
	def AT(E0,sl,hw=.25,eb=.02):B=eb+.5*A;D=F(floor(K*(E0-hw-eb-(sl+a))+.5));return H(l(A,D)[0]for A in C(n(L,H(A6,F(floor((E0-hw-B)/A)))),n(L,H(A6,F(ceil((E0+hw+B+a)/A))))+1))
	Y=n(D,G(350/A));AE=g(get_rg_wt=AQ,get_sf_wt=l,get_rg_bin=AR,get_sf_bin=AS,get_sf_nonprim=AT,segs=m,ret_1d_rg=U,ret_1d_sf=N,scale=K,bstep=A,W_MAX=E,pad=AL,sv_rg_sum_350=J(q[Y]),sv_rg_ref_350=U.co(AG)[Y],sv_sf_sum_350=J(t[Y]),sv_sf_ref_350=N.co(r)[Y]);AB[e]=AE;return AE
def verify_exact_w2d_default(M):K='segs';B=M.OP['slack'];L=478.;E=F(floor(O*(L-B)+.5));N=128-E;Z=H(F(floor(O*(19.+A*.01)+.5))/(19.+A*.01)for A in C(4501));Q=F(ceil(128.+O*B+.5+(Z-O)*L+.02));A=get_ret2d_exact_w(M,pmin=M.OP[BQ],B=M.OP[BP],odd=2,scale=O,bstep=.25);R=V(A[CF]-A[AW])/H(A[AW],1e-30);S=V(A[CE]-A[AV])/H(A[AV],1e-30);T,b=A[BO](468.25,B,P);U=A[BN](468.25,B,P);W=J(1 for A in C(4501)if not(6<=F(floor(O*(19.+A*.01)+.5))<=22 and V(F(floor(O*(19.+A*.01)+.5))-O*(19.+A*.01))<=.5+1e-12));I=c({A[1]for A in M.load_data()['pool_quad']['bins']if A[2]});X=J(1 for C in I if D(A[K](C,B,.25,.016))==2);Y=AL(1<=D(A[K](C,B,.25,.016))<=2 for C in I)and X>=18;return g(ok=E<=128 and N>=0 and Q<=255 and R<.0005 and S<.0005 and W==0 and .9<U<a and b<=T and Y,slack=B,bstep=A[CD],W_max=A['W_MAX'],pad_bits=G(A['pad'],4),u8_thr_max=E,u8_init_min=N,u8_max_val=Q,rg_marg_err=G(R,8),sf_marg_err=G(S,8),wp_errs=W,rg_468=G(U,6),sf_468=G(T,10),jump_bins_split=X,n_ng_bins=D(I),cm1_eps_b_segs_ok=Y)
Aa=I;PJ719_ON=True;AC={}
def get_exact_23_classes():
	S=bool(PJ719_ON)
	if S in AC:return AC[S]
	r=6;L={(0,0):Fr(1,2)};s=Fr(1,2)
	for O in C(1,r):t=Fr(1,3**O);L[2,O]=t;s-=t
	L[2,r]=s;assert J(L.values())==1
	def Q(x,y):
		A={}
		for((C,D),E)in x.items():
			for((F,G),H)in y.items():B=C+F,D+G;A[B]=A.get(B,Fr(0))+E*H
		return A
	u=Q(Q(Q(L,L),L),{(0,0):Fr(27,28),(6,0):Fr(1,28)});assert J(u.values())==1;a={}
	for((E,G),A)in u.items():O=n(E,12),n(G,12);a[O]=a.get(O,Fr(0))+A
	A0=(Fr(7,9),0,0),(Fr(1,9),6,0),(Fr(7,72),0,6),(Fr(1,72),0,9);b=Z(Fr(2,3))+Z(Fr(45,14))*q;d=Z(Fr(17,24))+Z(Fr(9,4))*q;T={}
	for(A1,I,K)in A0:
		for((E,G),A2)in a.items():T[I,K,E,G]=T.get((I,K,E,G),Fr(0))+A1*A2
	H=[];e=P;U=P;V=P;h=Fr(0)
	if S:
		W,Y=log2(7.),log2(19.)
		def v(q0,rf,rg,fd,km):
			A=q0;B={(0,0):Fr(A+1-rf-rg,A+1)};E=Fr(rf,A+1);F=Fr(rg,A+1)
			for D in C(1,km):G=Fr(rf,A+1)*Fr(A-1,A**D);H=Fr(rg,A+1)*Fr(A-1,A**D);B[D*fd,0]=G;B[0,D*fd]=H;E-=G;F-=H
			B[km*fd,0]=E;B[0,km*fd]=F;assert J(B.values())==1;return B
		def i(dd,zk):
			A={};C=Fr(0)
			for(D,B)in dd.items():
				if D==zk or Z(B)<1e-05:C+=B
				else:A[D]=B
			A[zk]=C;return A
		j=v(49,4,2,2,3);A3=i(Q(Q(j,j),j),(0,0));A4=i(v(19,4,2,1,4),(0,0));A5=i(T,(0,0,0,0));b+=Z(Fr(49,100))*W+Z(Fr(19,90))*Y;d+=Z(Fr(49,200))*W+Z(Fr(19,180))*Y;k={}
		for((l,m),o)in A3.items():
			for((A6,A7),A8)in A4.items():
				w=o*A8
				if w:R=l*W+A6*Y,m*W+A7*Y;k[R]=k.get(R,Fr(0))+w
		p={}
		for((I,K,E,G),A9)in A5.items():
			for((l,m),o)in k.items():A=A9*o;h+=A;R=(P,P)if Z(A)<1e-06 else(F(floor((I+E*q+l)*64.))/64.,F(floor((K+G*q+m)*64.))/64.);p[R]=p.get(R,Fr(0))+A
		for((M,N),A)in c(p.items()):
			B=Z(A)
			if M==0 and N==0:e+=B
			else:U+=B*M;V+=B*N;H.append((B,M,N))
	else:
		for((I,K,E,G),A)in c(T.items()):
			h+=A;B=Z(A)
			if I==0 and K==0 and E==0 and G==0 or B<1e-05:e+=B
			else:M=I+E*q;N=K+G*q;U+=B*M;V+=B*N;H.append((B,M,N))
	H.insert(0,(e,P,P));x=c({A[1]for A in H});y=c({A[2]for A in H});AA={B:A for(A,B)in f(x)};AB={B:A for(A,B)in f(y)};AD=X((A,AA[B],AB[C])for(A,B,C)in H);assert h==1 and U<=b+1e-12 and V<=d+1e-12;z=g(classes=X(H),u_vf=X(x),u_vg=X(y),sparse_fg=AD,ex_f_bits=b,ex_g_bits=d,trunc_f_bits=U,trunc_g_bits=V,n_classes=D(H));AC[S]=z;return z
def Ft(M,seed=20261123):import verify_bn254_v6 as A;return A._et_verify(M,get_exact_23_classes(),seed)
def split_ntt3_parts(M,R,lf,lg):
	C=Z(1<<51);E=4;K=ceil(R/C);F={};L=P;G=P
	for(a,N,D,O,Q)in(('f',M.KH_F_CAP,lf,448,7),('g',M.KH_G_CAP,lg,512,8)):b=M.pbits(0,D,N);A=ceil(b/E/64.);c=1.25506*2.**(.5*D)/(.5*D*W)+N*1.25506*2.**D/(D*W);d=ceil(log2(c));S=H(1,d-2);I=O//24;B=(Q+I)*C;e=ceil(log2(B));f=3.*(M.ntt3_F(A)+M.ntt3_F(B));T=e*(M.ntt3_F(B)+M.mul2_F(B)+16.*B);U=I*C*(2.*(2.*O*(12.*Q+16.))+2e4);V=I*C*1e2;g=E*S*(M.ntt3_F(A)+16.*A);h=R*6e5;i=R*35.*2.**19;X=E*K*(f+T+U+V)+K*S*(E*3.*M.ntt3_F(A)+3.*M.ntt3_F(B)+T+U+V)+g+h+i;F[a]=X;L+=X;J=H(2,ceil(log2(A)));j=Z(1<<J);Y=3.*Z(1<<J-2);k=Y if J>=3 and Y>=A else j;G=H(G,28.*k+24.*A+32.*B+8.*C)
	F['total_ir']=L;F['ram_log2']=log2(G);return F
def b1_delta_save_per_cell(M,raw_mult,p_min=24.,p_hi=A):
	B=p_min;K=[A2.comb(3,A)*(2./9.)**A*(2./3.)**(3-A)/(512./729.)for A in C(4)];E=P;H=F(G((p_hi-B)*4));A=(p_hi-B)/H
	for N in C(H):
		D=B+(N+.5)*A;O=2.**(D+.5*A);Q=J(K[A]*exp(-2.**32*(2./3.)**A/O)for A in C(4));I=L+AQ*Q
		if I<M.C_HIT_LO:E+=(M.C_HIT_LO-I)*log((D+.5*A)/(D-.5*A))
	return M._WKF*M.B1_PREF_COV*raw_mult*E
def _count_segs(Ad):
	J=re.compile('^\\s+[a-z][a-z0-9.]*\\b');E={};C=I;B=1
	for H in A7.ko(Ad):
		G=H.strip()
		if G.startswith(AA):C=G.split()[1];E.setdefault(C,0);B=1;continue
		if G.startswith(AJ):C=I;B=1;continue
		A=H.split(AH,1)[0].rstrip()
		if C is I or not A.strip()or A.endswith(j):continue
		if A.strip().startswith('.rept'):B=F(A.strip().split()[1]);continue
		if A.strip().startswith('.irp'):B=D(A.strip().split(',')[1:]);continue
		if A.strip().startswith(AX):B=1;continue
		if A.strip().startswith('.'):continue
		if J.match(A):E[C]+=B
	return E
def verify_v32_all(M,kernels_path,seed=20261123):
	Dx='bf_errs';Dy=DY;BR=seed;Am=kernels_path;L=random.Random(BR);Dz=Ft(M,seed=BR);D_=M._primes_upto(200)
	def C1(arr):
		A=arr
		if D(A)==1:return A[0],I,I
		B=D(A)//2;C,E=C1(A[:B]),C1(A[B:]);return C[0]*E[0],C,E
	Fw=C1(D_);C2=[]
	for k in C(64):
		BS=1
		for k in C(L.randint(3,9)):BS*=L.choice(D_)
		C2.append(BS)
	def C3(node,frags):
		E=frags
		if not E:return[]
		F,G,P=node
		if G is I:
			N=[]
			for(B,A)in E:
				H=0;J=A
				while J%F==0:J//=F;H+=1
				assert J==1 and H>=1;N.append((B,F,H))
			return N
		Q=G[0];K,L=[],[]
		for(B,A)in E:
			C=A2.gcd(A,Q%A)
			if C==1:L.append((B,A))
			elif C==A:K.append((B,A))
			else:
				O=C;D=A//C
				while b:
					M=A2.gcd(D,C)
					if M==1:break
					O*=M;D//=M
				K.append((B,O))
				if D>1:L.append((B,D))
		return C3(G,K)+C3(P,L)
	Fx=C3(Fw,As(f(C2)));E0={}
	for(A8,A9,CN)in Fx:E0.setdefault(A8,[]).append((A9,CN))
	CO=0
	for(A8,BS)in f(C2):
		E1=1
		for(A9,CN)in E0[A8]:E1*=A9**CN
		if E1!=BS:CO+=1
	c=M.R_BN254;E2=K(M.P_BN254,10,c);Fy=(1<<317)//c;Fz=E2*(1<<256)%c;F_=-K(c,-1,1<<64)&E
	def G0(a,b):
		A=0
		for B in C(4):D=a>>64*B&E;A+=D*b;F=A*F_&E;A=A+F*c>>64
		if A>=c:A-=c
		return A
	def E3(A):
		D=A<0;C=-A if D else A;F=(C>>256<<3|C>>192>>61)&E;G=F*Fy>>64;B=C-G*c
		if B>=c:B-=c
		if B>=c:B-=c
		assert 0<=B<c;return c-B if D and B else B
	CP=0
	for k in C(200):
		E4=L.randrange(-(1<<313),1<<313);E5=L.randrange(-(1<<313),1<<313);BT=L.randrange(-(1<<313),1<<313);G1=(E3(E4-BT)+G0(E3(E5+BT),Fz))%c;G2=(E4-BT+E2*(E5+BT))%c
		if G1!=G2:CP+=1
	E6=323;import stor_bound as W;HZ=W.main();Ha=W.SB(W.QA_MAX);Hb=F(W.cnt_b_up(W.QB_MAX+W.DELTA))+1;Au=W.K_STRIDES;CQ=W.F;G3=W.dn(CQ(314159265,100000000)**3/6);G4=W.dn(1/W.sqrt_up(W.det(W.G)));G5=W.sqrt_dn(W.QB_MAX*W.G_SC*CQ(W.W_A,W.s)*CQ(55100,100)**2)-W.E6.h;G6=F(G3*G5**6*G4/2)-1;G7=J(n(a,(1<<A)/Z(G6))for A in Au);AZ={};Av=I;G8=AK,Aq,Ap,Ao;E7={A+B for A in G8 for B in('_pre','','_tail')}
	for E8 in A7.ko(Am):
		CR=E8.strip()
		if CR.startswith(Dw):Av=CR.split()[1];AZ[Av]=[];continue
		if CR.startswith(AJ):Av=I;continue
		if Av in E7:
			u=E8.split(AH,1)[0].strip()
			if u:AZ[Av].append(u)
	def w(sn,ents,bp,wa,r24=0,r25=0,r26=0):
		g='lsl';h='#16';d='x';Z='x1';O='x24';P=ents;L=AZ.get(sn+'_pre',[])+AZ.get(sn,[])+AZ.get(sn+'_tail',[]);J,K=[],0
		while K<D(L):
			if L[K].startswith(C5):
				p=F(L[K].split()[1]);K+=1;i=[]
				while K<D(L)and L[K]!=AX:i.append(L[K]);K+=1
				J.extend(i*p)
			elif L[K]!=AX:J.append(L[K])
			K+=1
		if sn==AK:
			e=D(P)>>3<<3;q=P[:e];a=P[e:];B={f"x{A}":0 for A in C(32)};B.update(x10=bp,x19=wa&255,x22=0,x23=e*8,x24=0,x25=D(a)*8);f={J[A][:-1]:A for A in C(D(J))if J[A].endswith(j)};M=b=T;Q={};H=R=0
			while H<D(J):
				N=J[H]
				if N.endswith(j):H+=1;continue
				R+=1;A=[A for A in N.replace('[',y).replace(']',y).replace(U,y).split()if A];G=A[0]
				if G==_B:
					r=F(A[2][1:]);k=B[A[2]];S=F(A[1][1:])
					if k&63 or S&1 or S>22 or r in C(S,S+8):raise o('unaligned or overlapping ld64b')
					for l in C(8):B[f"x{S+l}"]=q[k//8+l]
				elif G==CC and A[1:5]==[B0,Z,O,h]:B[B0],B[Z]=a[B[O]//8],a[B[O]//8+1];B[O]+=16
				elif G==BM and A[1:4]==[B0,O,'#8']:B[B0]=a[B[O]//8];B[O]+=8
				elif G==BL and D(A)==3:V,W=B[A[1]],B[A[2]];M=V>=W;b=V==W
				elif G==CB:B[A[1]]=B[A[2]]>>F(A[3][1:])
				elif G=='and':B[A[1]]=B[A[2]]&F(A[3][1:])
				elif G=='adr':B[A[1]]=f[A[2]]*4
				elif G=='br':H=B[A[1]]//4;continue
				elif G==Al:X=B[A[3]]<<F(A[5][1:])if D(A)==6 and A[4]==g else B[A[3]];B[A[1]]=B[A[2]]-X&E
				elif G==BK:X=F(A[3][1:])if A[3].startswith(_A)else B[A[3]];B[A[1]]=B[A[2]]+X&E
				elif G==CA:Y=B[A[2]];Q[Y]=Q.get(Y,0)+(B[d+A[1][1:]]&255)&255
				elif G==C9:
					if not B[A[1]]>>F(A[2][1:])&1:H=f[A[3][:-1]if A[3].endswith('f')else A[3]];continue
				elif G in(An,BJ):
					if not M if G==An else M:H=f[A[1][:-1]if A[1].endswith('f')else A[1]];continue
				elif G==Ak:break
				else:raise o(N)
				H+=1
			return Q,R
		B={f"x{A}":0 for A in C(32)};B.update(x10=bp,x19=wa&255,x22=0,x23=D(P)*8,x24=r24,x25=r25,x26=r26);M=b=T;Q={};H=R=0;I=lambda s:B[d+s[1:]]&(4294967295 if s[0]=='w'else E)
		def c(s,v):B[d+s[1:]]=v&(4294967295 if s[0]=='w'else E)
		def m(tg):return next(A for A in(C(H+1,D(J))if tg.endswith('f')else C(D(J)))if J[A]==(tg[:-1]if tg.endswith('f')else tg)+j)
		while H<D(J):
			N=J[H]
			if N.endswith(j):H+=1;continue
			R+=1;A=[A for A in N.replace('[',y).replace(']',y).replace(U,y).split()if A];G=A[0]
			if G==CC and A[1:5]==[B0,Z,AY,h]:n=B[AY]//8;B[B0],B[Z]=P[n],P[n+1];B[AY]+=16
			elif G==BM and A[1:4]==[B0,AY,'#8']:B[B0]=P[B[AY]//8];B[AY]+=8
			elif G==BL and D(A)==3:V,W=I(A[1]),I(A[2]);M=V>=W;b=V==W
			elif G==CB and D(A)==4:
				s=F(A[3][1:])if A[3].startswith(_A)else I(A[3])&63
				if A[3]=='#48':raise o(N)
				c(A[1],I(A[2])>>s)
			elif G=='bic'and D(A)==4:c(A[1],I(A[2])&~F(A[3][1:]))
			elif G==Al:c(A[1],I(A[2])-I(A[3]))
			elif G==BK:X=I(A[3])<<F(A[5][1:])if D(A)==6 and A[4]==g else I(A[3]);c(A[1],I(A[2])+X)
			elif G==CA:Y=I(A[2]);Q[Y]=Q.get(Y,0)+(I(A[1])&255)&255
			elif G==C9:
				if I(A[1])>>F(A[2][1:])&1==0:H=m(A[3]);continue
			elif G in(An,'b.hi',BJ):
				if not M if G==An else M if G==BJ else M and not b:H=m(A[1]);continue
			elif G==Ak:break
			else:raise o(N)
			H+=1
		return Q,R
	G9=AL('#48'not in'\n'.join(AZ.get(A,[]))for A in E7);r=0 if G9 and Au==(49,52)and M.C_LIST_B1>=5.78 else 1;CS=0
	for h in Au:
		i=1<<h
		for x in(4,8):
			for CT in(1,-1):
				z=(1<<63)+(1<<60)if h==52 and x==8 and CT==-1 else L.randrange(1<<40,(1<<63)-x*i-16);AN=[]
				for k in C(16):E9=L.randrange(x);d=L.randrange(1,i);p=E9 if CT>0 else x-1-E9;AN.append((p,d,p<<h|d))
				EA=x==8 and CT==1
				if EA:AN[0],AN[1],AN[2],AN[3]=(1,1,1<<h|1),(0,i-1,i-1),(1,0,i),(7,i-1,7<<h|i-1)
				Aw,Ax=(0,1)if EA else(L.randrange(x),L.randrange(x));AA=L.randrange(x);Ay=L.randrange(AA,x);BU=[A[2]for A in AN];(l,Hc),(GA,Hd),(GB,He),(GC,Hf)=w(AK,BU,z,13),w(Aq,BU,z,13,r25=(Aw+1<<h)-1),w(Ap,BU,z,13,r25=Ax<<h),w(Ao,BU,z,13,r24=h,r25=AA,r26=Ay-AA);CU,CV,CW,CX={},{},{},{}
				for(p,d,EB)in AN:
					CS+=1;m=z+p*i+d
					if EB>=1<<55 or z+EB!=m or m>=1<<64:r+=1
					CU[m]=CU.get(m,0)+13&255
					if p<=Aw:CV[m]=CV.get(m,0)+13&255
					if p>=Ax:CW[m]=CW.get(m,0)+13&255
					if AA<=p<=Ay:CX[m]=CX.get(m,0)+13&255
				if l!=CU or GA!=CV or GB!=CW or GC!=CX:r+=1
	for h in Au:
		i=1<<h;z=1<<50;Aw,Ax,AA,Ay=3,2,1,5
		for AO in(0,1,7,8,15,16,17,19,31,33,64,71):
			EC=[(L.randrange(8),L.randrange(1,i))for A in C(AO)];GD=[A<<h|B for(A,B)in EC]
			for(BV,BW,CY,CZ,GE)in((AK,{},lambda j:b,146./64.,16.5),(Aq,g(r25=(Aw+1<<h)-1),lambda j:j<=Aw,74./16.,11.55),(Ap,g(r25=Ax<<h),lambda j:j>=Ax,74./16.,11.55),(Ao,g(r24=h,r25=AA,r26=Ay-AA),lambda j:AA<=j<=Ay,106./16.,11.55)):
				GF,GG=w(BV,GD,z,13,**BW);Ca={}
				for(p,d)in EC:
					if CY(p):m=z+p*i+d;Ca[m]=Ca.get(m,0)+13&255
				if GF!=Ca or GG>CZ*AO+GE:r+=1
	Az=[];A_={};Cb=T;B1=I
	for u in A7.ko(Am):
		Q=u.strip()
		if Q in('//@seg x16_bfi_copy_page','//@seg x16_bfi_copy'):Cb=b;continue
		if Q==AJ:Cb=T;continue
		if not Cb or not Q or Q.startswith(AH):continue
		if Q.startswith('.rept'):GH=F(Q.split()[1]);B1=[];continue
		if Q.startswith(AX):
			for k in C(GH):Az.extend(B1)
			B1=I;continue
		if Q.endswith(j):A_[Q[:-1]]=D(Az);continue
		if B1 is not I:B1.append(Q)
		else:Az.append(Q)
	def BX(B6,s0,r,DE=64):
		G={};A={11:r,15:s0,25:DE,8:16384};E=I=0;J=T
		while E<D(Az):
			B=Az[E];I+=1;E+=1
			if B.startswith('cbz x11,'):
				if A[11]==0:E=A_[B.split(U)[1].strip()]
			elif B=='lsr x12, x11, #3':A[12]=A[11]>>3
			elif B=='add x16, x15, x12, lsl #6':A[16]=A[15]+(A[12]<<6)
			elif B=='and x13, x12, #15':A[13]=A[12]&15
			elif B=='adr x14, copy_end':A[14]=A_['copy_end']*4
			elif B=='sub x14, x14, x13, lsl #4':A[14]-=A[13]<<4
			elif B=='br x14':E=A[14]//4
			elif B=='ld64b x0, [x15]':
				if A[15]&63:raise o('unaligned ld64b')
				for H in C(8):A[H]=B6[A[15]+8*H]
			elif B=='add x15, x15, #64':A[15]+=64
			elif B=='st64b x0, [x25]':
				if A[25]&63:raise o('unaligned st64b')
				for H in C(8):G[A[25]+8*H]=A[H]
			elif B=='add x25, x25, #64':A[25]+=64
			elif B=='cmp x15, x16':J=A[15]<A[16]
			elif B.startswith('b.lo '):
				if J:E=A_[B.split()[1]]
			elif B.startswith('tbz x11, #'):
				K=F(B.split(_A)[1].split(',')[0])
				if not A[11]>>K&1:E=A_[B.split(U)[2].strip()]
			elif B=='ldp x0, x1, [x15], #16':A[0]=B6[A[15]];A[1]=B6[A[15]+8];A[15]+=16
			elif B=='stp x0, x1, [x8, #-16]!':A[8]-=16;G[A[8]]=A[0];G[A[8]+8]=A[1]
			elif B=='ldr x0, [x15], #8':A[0]=B6[A[15]];A[15]+=8
			elif B=='str x0, [x8, #-8]!':A[8]-=8;G[A[8]]=A[0]
			elif B==Ak:break
			else:raise o(B)
		return G,A,I
	for v in(0,1,2,3,7,8,15,16,63,64,65,127,128,129,255,256,1968):
		AB=1<<40;AC={AB+8*A:3405643776+A for A in C(v)};GI,BY,ED=BX(AC,AB,v);EE=v>>3<<3
		if At(GI.values())!=At(AC.values())or BY[25]>BY[8]or BY[25]!=64+8*EE or BY[8]!=16384-8*(v-EE)or ED>v*(34./64.)+18.5+1e-09:r+=1
		if v==1968 and(ED+59.)/1968.>.585:r+=1
	AB=1<<40;EF=2005;AC={AB+8*A:3405643776+A for A in C(EF)};GJ,BZ,k=BX(AC,AB,1968)
	if BZ[15]&63 or BZ[15]!=AB+15744 or BZ[8]!=16384:r+=1
	GK,Ba,k=BX(AC,BZ[15],EF-1968)
	if At(AM(GJ.values())+AM(GK.values()))!=At(AC.values())or Ba[25]>Ba[8]or Ba[25]!=320 or Ba[8]!=16344:r+=1
	for AO in(0,1,7,8,15,19,37,71):
		B2=41;i=1<<B2;Cc=1<<50;EG,EH,Cd,EI=3,2,1,5;EJ=[(L.randrange(8),L.randrange(1,i))for A in C(AO)];GL=[A<<B2|B for(A,B)in EJ];AC={AB+8*A:GL[A]for A in C(AO)};EK,EL,k=BX(AC,AB,AO);GM=[EK[A]for A in C(64,EL[25],8)];GN=[EK[A]for A in C(EL[8],16384,8)]
		for(BV,BW,CY,CZ)in((Aq,g(r25=(EG+1<<B2)-1),lambda j:j<=EG,74./16.),(Ap,g(r25=EH<<B2),lambda j:j>=EH,74./16.),(Ao,g(r24=B2,r25=Cd,r26=EI-Cd),lambda j:Cd<=j<=EI,106./16.)):
			GO,GP=w(BV,GM,Cc,13,**BW);GQ,GR=w(BV,GN,Cc,13,**BW);Ce=g(GO)
			for(EM,GS)in GQ.items():Ce[EM]=Ce.get(EM,0)+GS&255
			Cf={}
			for(EN,GT)in EJ:
				if CY(EN):EO=Cc+EN*i+GT;Cf[EO]=Cf.get(EO,0)+13&255
			if Ce!=Cf or GP+GR>CZ*AO+23.1:r+=1
	EP=[(L.randrange(8),L.randrange(1,1<<41))for A in C(33)];EQ=[A<<41|B for(A,B)in EP];GU,GV=w(AK,EQ[:19],1<<50,13);GW,GX=w(AK,EQ[19:],1<<50,13);Cg=g(GU)
	for(B3,GY)in GW.items():Cg[B3]=Cg.get(B3,0)+GY&255
	Ch={}
	for(p,d)in EP:B3=(1<<50)+(p<<41)+d;Ch[B3]=Ch.get(B3,0)+13&255
	if Cg!=Ch or GV+GX>33*(146./64.)+33.:r+=1
	Ci=0;Bb=[10,250,(1<<32)+500,(1<<32)+900,(1<<33)+1200,(1<<33)+1205,(1<<33)+1299,(1<<33)+1400,(1<<33)+1555];Bc=[];Cj=Bb[0];Bd=[0];Ck=Bb[0]
	for d in Bb[1:]:
		N=d-Ck
		if N>=1<<32:Bc.append((Cj,Bd));Cj=d;Bd=[0];Ck=d
		else:Bd.append(N);Ck=d
	Bc.append((Cj,Bd));Cl=1<<50;Cm=17;B4={};Cn={}
	for d in Bb:Cn[Cl+d]=Cn.get(Cl+d,0)+Cm&255
	for(GZ,B5)in Bc:
		AD=Cl+GZ
		for Be in C(0,D(B5),2):
			ER=B5[Be]|(B5[Be+1]<<32 if Be+1<D(B5)else 0);AD=AD+(ER&4294967295)&E;B4[AD]=B4.get(AD,0)+Cm&255
			if Be+1<D(B5):AD=AD+(ER>>32)&E;B4[AD]=B4.get(AD,0)+Cm&255
	if B4!=Cn or D(Bc)!=3:Ci+=1
	ES=M.load_data()[DZ];ET=ES['GA'][0][0]/3.;Ga=n(V(Z(M.U_BN254+1)*complex(A,B)+2.)for(A,B)in ES['EMB_W']);EU=572.**2*M.QA_MAX/ET;Gb=782.76**2*M.QB_MAX/ET;Gc=a/(EU*EU);EV=Gb/(Ga*Gc);EW=H(6.*log2(a+EV),-6.*log2(a-EV));A0=M.OP['slack'];EX=478.;Co=F(floor(O*(EX-A0)+.5));EY=128-Co;Gd=H(F(floor(O*(24.+A*.01)+.5))/(24.+A*.01)for A in C(3701));EZ=F(ceil(128.+O*A0+.5+(Gd-O)*EX+.02));q=get_ret2d_u8(M,pmin=M.OP[BQ],B=M.OP[BP],odd=2);Ea=V(q[CF]-q[AW])/H(q[AW],1e-30);Eb=V(q[CE]-q[AV])/H(q[AV],1e-30);Ec,Ge=q[Dv](468,A0);Gf=q[Du](468,A0);Gg=q['ret_1d_sf'].survivor_upper(468.,A0,ex=P);Bf,Bg=q[CD],q['dstep'];Bh=0
	for Ed in[24.51]+[24.+A*.01 for A in C(3701)]:
		Cp=F(floor(O*Ed+.5));Cq=G(Ed/Bf);Ee=Cq*Bf-Cp/O
		if Cq*Bf-ceil(Ee/Bg)*Bg>Cp/O+1e-12:Bh+=1
		if Cq*Bf-floor(Ee/Bg)*Bg<Cp/O-1e-12:Bh+=1
	Ef=M.rho(33.5);Eg=M.rho(4e1);Eh=1e-60<Ef<1e-55 and 1e-75<Eg<1e-70 and D(M.rho_tab_1024())>=41984;Ei=get_ret2d_u8(M,pmin=14,B=3e1,odd=2,max_bits=60);Gh=M._primes_upto(600);Ej=M._isp;Gi=M._brent;B6={}
	def Ek(n_v):
		C=n_v
		if C in B6:return B6[C]
		B=C;A={}
		for D in Gh:
			if D*D>B:break
			if B%D==0:
				G=0
				while B%D==0:B//=D;G+=1
				A[D]=G
		if B==1:B6[C]=A;return A
		if Ej(B):A[B]=1;B6[C]=A;return A
		F=[B]
		while F:
			E=F.pop()
			if E==1:continue
			if Ej(E):A[E]=A.get(E,0)+1
			else:H=Gi(E);F.append(H);F.append(E//H)
		B6[C]=A;return A
	Cr=600;Aa=22.;Bi=El=Em=0;Gj=F(2.**49.5);Gk=1<<50;Gl=random.Random(BR^23100)
	for k in C(Cr):
		while b:
			Cs=Gl.randrange(Gj,Gk)
			if Cs%6 in(1,5):break
		En=Ek(Cs);Gm=J(F(floor(O*log2(A)+.5))for A in En if 1<<14<=A<1<<30);Gn=F(floor(O*(log2(Cs)-Aa)+.5));Eo=Gm>=Gn
		if Eo:Em+=1
		if AL(A<1<<30 for A in En):
			Bi+=1
			if Eo:El+=1
	Bj=El/H(1,Bi);Hg=sqrt(Bj*(a-Bj)/H(1,Bi));Bk=Em/Z(Cr);Hh=sqrt(Bk*(a-Bk)/Z(Cr));Ep=Ei[Du](50,Aa);Eq,k=Ei[Dv](49,Aa);Er=Bi>=200 and Bj>=Ep and Bk<=Eq;s=get_ret2d_exact_w(M,pmin=M.OP[BQ],B=M.OP[BP],odd=2,scale=O,bstep=.5);Es=get_ret2d_exact_w(M,pmin=M.OP[BQ],B=M.OP[BP],odd=2,scale=O,bstep=1.);Et=V(s[CF]-s[AW])/H(s[AW],1e-30);Eu=V(s[CE]-s[AV])/H(s[AV],1e-30);Ct,Go=s[BO](468.25,A0,P);Cu=s[BN](468.25,A0,P);Cv,k=Es[BO](468.25,A0,P);Ev=Es[BN](468.25,A0,P);Cw=0
	for Gp in C(4501):
		Ew=19.+Gp*.01;Ex=F(floor(O*Ew+.5))
		if not(6<=Ex<=22 and V(Ex-O*Ew)<=.5+1e-12):Cw+=1
	Ey=get_ret2d_exact_w(M,pmin=14,B=3e1,odd=2,scale=O,bstep=.5,max_bits=60);Gq=random.Random(BR^23100);Cx=0;Cy=Cz=C_=D0=P
	for Gr in C(8):
		Bl=46.+.5*Gr;Gs=Bl+.5;Gt,Gu=F(2.**Bl),F(2.**Gs);Ez=Ey[BN](Bl+.25,Aa,P);E_,k=Ey[BO](Bl+.25,Aa,P);D1=150;D2=F0=F1=0
		for k in C(D1):
			while b:
				D3=Gq.randrange(Gt,Gu)
				if D3%6 in(1,5):break
			F2=Ek(D3);Gv=J(F(floor(O*log2(A)+.5))for A in F2 if 1<<14<=A<1<<30);Gw=F(floor(O*(log2(D3)-Aa)+.5));F3=Gv>=Gw
			if F3:F1+=1
			if AL(A<1<<30 for A in F2):
				D2+=1
				if F3:F0+=1
		Bm=F0/H(1,D2);Gx=sqrt(Bm*(a-Bm)/H(1,D2));Bn=F1/Z(D1);Gy=sqrt(Bn*(a-Bn)/Z(D1));Cy+=Bm;Cz+=Ez;C_+=Bn;D0+=E_
		if Bm+2.5*Gx>=Ez and Bn-2.5*Gy<=E_:Cx+=1
	F4=V(Cu-Ev)<.002 and V(Ct-Cv)/H(Cv,1e-30)<.03;F5=Et<.0005 and Eu<.0005 and Cw==0 and .9<Cu<a and Go<=Ct and F4 and Cx==8 and Cy/8.>=Cz/8. and C_/8.<=D0/8.;Bo=0;D4=0;F6=[(A*7+13)%729<<3|A*3+5&7 for A in C(729)for B in C(8)]
	for Bp in C(729):
		Gz=F6[Bp<<3]
		for G_ in C(8):
			if F6[Bp<<3|G_]!=Gz:D4+=1
	F7={}
	for B7 in C(8):
		for Bq in(-4194304,-4194303,-2100000,-1000001,-3,-2,-1,0,1,2,3,1234567,2100000,4194303):
			H0=Bq&4294967295;Bp=(B7*89+V(Bq))%729;H1=Bp<<3|B7;D5=H0&~(7<<23)|(H1&7)<<23;H2=D5-(1<<32)if D5&1<<31 else D5;A8=(1<<26)+H2;H3=(B7|B7<<3)>>Bq%3&7
			if not 0<=A8<1<<27:Bo+=1;continue
			D6=A8-(1<<26);D7=D6>>23&7;F8=D6&8388607;F9=F8-(1<<23)if D6<0 else F8;FA=(D7|D7<<3)>>F9%3&7
			if D7!=B7 or F9!=Bq or FA!=H3 or A8 in F7:Bo+=1
			F7[A8]=FA
	FB=Ea<.001 and Eb<.001 and Ec>=Gg and .9<Gf<a and Ge<=Ec and Bh==0 and Er and Eh;FC=EW<=.02 and Co<=128 and EY>=0 and EZ<=255 and FB and Bo==0 and D4==0;D8=0;v=128;H4=[128-L.randint(90,127)for A in C(v)];B8=[H4[:]for A in C(8)];FD=set()
	for A3 in C(8):
		for Ab in C(v):
			if L.random()<.03:B8[A3][Ab]=B8[A3][Ab]+L.randint(100,130)&255
			if B8[A3][Ab]&128:FD.add((A3,Ab))
	FE=set()
	for D9 in C(0,v,8):
		FF=0
		for A3 in C(8):
			FG=0
			for B9 in C(8):FG|=B8[A3][D9+B9]<<8*B9
			FF|=FG
		if FF&0x8080808080808080:
			for A3 in C(8):
				for B9 in C(8):
					if B8[A3][D9+B9]&128:FE.add((A3,D9+B9))
	if FE!=FD:D8+=1
	A=_count_segs(Am);BA=66./128.+109.5/1968.;FH=A.get(Aj)==19 and A.get(C8)==16 and A.get(Ai)==139 and A.get(C7)==8 and A.get('x16_bfi_copy_page')==7 and A.get(Ah)==78 and 66./128.+74./1968.<=.585 and M.C_SB_ENTER_X4>=64. and A.get(AK)==290 and A.get(Aq)==74 and A.get(Ap)==74 and A.get(Ao)==106 and 29e1/128.+BA<=M.C_B2_INT_X4 and 74./16.+BA<=M.C_B2_BND1_HIT and 42./16.+BA<=M.C_B2_BND1_MISS and 106./16.+BA<=M.C_B2_BND_HIT and 74./16.+BA<=M.C_B2_BND_MISS and A.get(Ag)==131 and A.get(AU)==645 and 773./4096.<=M.C_SCAN_G8 and A.get('init4_u8')==11 and A.get(_C)==43 and 53./256.<=M.C_SCAN_ZERO;H5=M.pbits(0,62.9375,a);DA=ceil(H5/64.);DB=8*DA
	def H6(m_v):A=H(2,ceil(log2(m_v)));B=1<<A;C=3*(1<<A-2)if A>=3 else B;return C if A>=3 and C>=m_v else B
	def DC(m_v,m_base=1<<53):
		B=m_base;A=m_v
		if A<=B:return 2*(8*H6(A))+2*(8*A)
		C=(A+1)//2;return H(DC(C,B),16*(C+2)+DC(C+2,B))
	BB=0
	for FI in C(61):
		H7=J(ceil(DA/(1<<A))for A in C(1,FI+1));FJ=H(1,ceil(DA/(1<<FI)));FK=8*H7+8*(2*FJ)+DC(FJ)
		if FK>BB:BB=FK
	A4,A5,AE=M.NTT3_PRIMES;FL=(1<<53)//2*(E*E)<A4*A5*AE;H8=K(A4,-1,A5);H9=K(A4*A5%AE,-1,AE);FM={}
	for DD in M.NTT3_PRIMES:
		DE=3
		while K(DE,(DD-1)//2,DD)==1:DE+=1
		FM[DD]=DE
	def A6(A_v,N_v,p_v,inv_f=T):
		O=inv_f;E=N_v;A=p_v;L=K(FM[A],(A-1)//E,A)
		if O:L=K(L,-1,A)
		B=[B%A for B in A_v]+[0]*(E-D(A_v));G=0
		for F in C(1,E):
			I=E>>1
			while G&I:G^=I;I>>=1
			G^=I
			if F<G:B[F],B[G]=B[G],B[F]
		H=2
		while H<=E:
			R=K(L,E//H,A);M=H>>1
			for F in C(0,E,H):
				N=1
				for J in C(M):P=B[F+J];Q=B[F+J+M]*N%A;B[F+J]=(P+Q)%A;B[F+J+M]=(P-Q)%A;N=N*R%A
			H<<=1
		if O:S=K(E,-1,A);B=[B*S%A for B in B]
		return B
	BC=[0];Br=[0]
	def BD(nb):
		BC[0]+=nb
		if BC[0]>Br[0]:Br[0]=BC[0]
	def DF(nb):BC[0]-=nb
	def HA(A_v,B_v,m_o):
		I=B_v;J=A_v;B=m_o;A=1<<H(2,ceil(log2(H(1,B))));BD(16*A);D=A6(J,A,A4);F=A6(I,A,A4);P=A6([D[A]*F[A]%A4 for A in C(A)],A,A4,b)[:B];BD(8*B);D=A6(J,A,A5);F=A6(I,A,A5);Q=A6([D[A]*F[A]%A5 for A in C(A)],A,A5,b)[:B];BD(8*B);D=A6(J,A,AE);F=A6(I,A,AE);R=A6([D[A]*F[A]%AE for A in C(A)],A,AE,b)[:B];K=[0]*B;L=0
		for G in C(B):M=P[G];S=(Q[G]-M)*H8%A5;N=M+A4*S;T=(R[G]-N)*H9%AE;O=N+A4*A5*T+L;K[G]=O&E;L=O>>64
		DF(16*B+16*A);return K
	def Bs(A_v,B_v,m_o,m_base=8):
		V=B_v;W=A_v;O=m_base;I=m_o
		if I<=O:return HA(W,V,I)
		e=(I+1)//2;B=(e+1)//2;P,Q=W[:B],W[B:];R,S=V[:B],V[B:];Z=Bs(P,R,2*B,O);a=Bs(Q,S,H(1,I-2*B),O);K=H(D(P),D(Q))+1;L=H(D(R),D(S))+1;M=K+L;BD(8*(K+L+M));b=[0]*K;F=0
		for A in C(K):G=(P[A]if A<D(P)else 0)+(Q[A]if A<D(Q)else 0)+F;b[A]=G&E;F=G>>64
		c=[0]*L;F=0
		for A in C(L):G=(R[A]if A<D(R)else 0)+(S[A]if A<D(S)else 0)+F;c[A]=G&E;F=G>>64
		T=Bs(b,c,M,O)
		for d in(Z,a):
			X=0
			for A in C(M):
				Y=T[A]-(d[A]if A<D(d)else 0)-X
				if Y<0:T[A]=Y+(1<<64);X=1
				else:T[A]=Y;X=0
		J=[0]*I
		for(A,N)in f(Z):J[A]=N
		for(A,N)in f(a):
			if 2*B+A<I:J[2*B+A]=N
		F=0
		for(A,N)in f(T):
			if B+A<I:G=J[B+A]+N+F;J[B+A]=G&E;F=G>>64
		U=B+M
		while F and U<I:G=J[U]+F;J[U]=G&E;F=G>>64;U+=1
		DF(8*(K+L+M));return J
	FN=[L.randrange(1<<64)for A in C(32)];FO=[L.randrange(1<<64)for A in C(32)];BD(1024);HB=Bs(FN,FO,64,m_base=8);DF(1024)
	def DG(L_v):
		A=0
		for B in C(D(L_v)-1,-1,-1):A=A<<64|L_v[B]
		return A
	HC=DG(HB)==DG(FN)*DG(FO)and BC[0]==0 and Br[0]<4096;DH=M._primes_upto(8200)[:1024];assert D(DH)==1024;AF=As(DH);DI=J(A.bit_length()for A in AF)
	while D(AF)>1:AF=[AF[A]*AF[A+1]for A in C(0,D(AF),2)];DI+=J(A.bit_length()for A in AF)
	FP=AF[0];Bt=FP.bit_length();Ac=0;BE=0
	def DJ(arr):
		A=arr;nonlocal Ac,BE
		if D(A)==1:return A[0]
		B=D(A)//2;C=DJ(A[:B]);E=C.bit_length();Ac+=E
		if Ac>BE:BE=Ac
		F=DJ(A[B:]);Ac-=E;return C*F
	HD=DJ(DH);HE=BB/DB;FQ=HD==FP and Ac==0 and BE<1.02*Bt and FL and HC and BB<5.*DB and 8*DB<1<<64 and DI>9.*Bt
	def Ad(x):return x&E
	def HF(a,b):A=(a&E)*(b&E);return A&E,A>>64&E
	def AP(x,n):x&=(1<<64*n)-1;return[x>>64*A&E for A in C(n)]
	def Bu(L):
		A=0
		for B in C(D(L)-1,-1,-1):A=A<<64|L[B]&E
		return A
	def HG(A):
		B=0
		while B<8 and A[B]==0:B+=1
		G=A[B];F=(G&-G).bit_length()-1;H=[0]*8
		for D in C(8):
			if D+B<8:I=A[D+B]>>F;J=A[D+B+1]<<64-F&E if F>0 and D+B+1<8 else 0;H[D]=I|J
		return H
	FR=[];FS=T
	for u in A7.ko(Path(__file__).with_name(Dy)).read().splitlines():
		Q=u.split('//',1)[0].strip()
		if u.strip()=='//@seg inv64_odd':FS=b;continue
		if FS:
			if u.strip()==_c:break
			if Q and not Q.endswith(j):FR.append(Q)
	def DK(a):
		A=[a&E,0,0,0]
		for C in FR:
			if C==Ak:break
			D,G=C.split(I,1);B=[A.strip()for A in G.split(',')]
			if D=='mov':A[F(B[0][1:])]=F(B[1][1:])
			elif D==_k:A[F(B[0][1:])]=Ad(A[F(B[1][1:])]*A[F(B[2][1:])])
			elif D==Al:A[F(B[0][1:])]=Ad(A[F(B[1][1:])]-A[F(B[2][1:])])
			else:raise RuntimeError(C)
		assert Ad(a*A[1])==1;return A[1]
	FT=A.get(Dt,0)+8*(A.get(Ds,0)+A.get(Dr,0)+A.get(Dq,0)+A.get(Dp,0)+A.get(Do,0))+A.get(Dn,0)+A.get(Dm,0)+A.get(Dl,0)+A.get(CM,0)+20;DL=[];Bv={};FU=T
	for u in A7.ko(Path(__file__).with_name(Dy)).read().splitlines():
		Q=u.strip()
		if Q=='//@seg cios8_setup':FU=b;continue
		if FU:
			if Q.startswith(Dw)or Q.startswith(AJ)or not Q or Q.startswith(AH):
				if Q==AJ and Bv.get(CM)is not I:break
				continue
			if Q.endswith(j):Bv[Q[:-1]]=D(DL)
			else:S,Y=Q.split(I,1);DL.append((S,Y))
	def B(k):return 32 if k==C0 else F(k[1:])
	X=[]
	for(S,Y)in DL:
		if S in(BI,C4):R,e,DM=Y.split(U,2);l=[A.strip()for A in DM.strip()[1:-1].split(U)];X.append((0 if S==BI else 18,B(R.strip()),B(e.strip()),B(l[0]),F(l[1][1:])//8 if D(l)>1 else 0))
		elif S in(BM,C6):
			N,DM=Y.split(U,1);l=[A.strip()for A in DM.strip()[1:-1].split(U)];DN=S==C6
			if D(l)==1:X.append((1 if DN else 2,B(N.strip()),B(l[0]),0,0))
			elif l[1].startswith(_A):X.append((1 if DN else 2,B(N.strip()),B(l[0]),F(l[1][1:])//8,0))
			else:X.append((3 if DN else 4,B(N.strip()),B(l[0]),B(l[1]),0))
		elif S=='mov':N,AQ=[A.strip()for A in Y.split(U)];X.append((5,B(N),F(AQ[1:]),0,0))
		elif S==_k:N,R,e=[A.strip()for A in Y.split(U)];X.append((6,B(N),B(R),B(e),0))
		elif S=='umulh':N,R,e=[A.strip()for A in Y.split(U)];X.append((7,B(N),B(R),B(e),0))
		elif S=='adds':N,R,e=[A.strip()for A in Y.split(U)];X.append((8,B(N),B(R),B(e),0))
		elif S in(B_,_n):N,R,e=[A.strip()for A in Y.split(U)];X.append((9 if S==B_ else 19,B(N),B(R),B(e),0))
		elif S==BK:N,R,AQ=[A.strip()for A in Y.split(U)];X.append((10,B(N),B(R),F(AQ[1:]),0))
		elif S==Al:N,R,AQ=[A.strip()for A in Y.split(U)];X.append((11,B(N),B(R),F(AQ[1:]),0))
		elif S=='subs':N,R,e=[A.strip()for A in Y.split(U)];X.append((12,B(N),B(R),B(e),0))
		elif S=='sbcs':N,R,e=[A.strip()for A in Y.split(U)];X.append((13,B(N),B(R),B(e),0))
		elif S==BL:R,AQ=[A.strip()for A in Y.split(U)];X.append((14,B(R),F(AQ[1:]),0,0))
		elif S==An:X.append((15,Bv[Y.strip()],0,0,0))
		elif S=='cbnz':R,HH=[A.strip()for A in Y.split(U)];X.append((16,B(R),Bv[HH],0,0))
		elif S=='csel':N,R,e,Ab=[A.strip()for A in Y.split(U)];assert Ab=='hs';X.append((17,B(N),B(R),B(e),0))
		else:raise o(S)
	def FV(A,B,N,n0inv):
		M={0:As(A),1:As(B),2:As(N),4:[0]*10,17:[0]*8};C=[0]*33;C[0]=0;C[1]=1;C[2]=2;C[3]=n0inv&E;C[4]=4;C[7]=3735928559;C[8]=99;C[17]=17;K=0;O=0;R=0;U=D(X)
		while O<U:
			G,F,H,I,Q=X[O];O+=1;R+=1
			if G==0:J=M[I];J[Q]=C[F];J[Q+1]=C[H]
			elif G==1:J=M[H];assert 0<=I<D(J);J[I]=C[F]
			elif G==2:J=M[H];assert 0<=I<D(J);C[F]=J[I]if F<32 else 0
			elif G==3:J=M[H];P=C[I];assert 0<=P<D(J);J[P]=C[F]
			elif G==4:J=M[H];P=C[I];assert 0<=P<D(J);C[F]=J[P]if F<32 else 0
			elif G==5:C[F]=H
			elif G==6:C[F]=C[H]*C[I]&E
			elif G==7:C[F]=C[H]*C[I]>>64&E
			elif G==8:L=C[H]+C[I];K=1 if L>E else 0;C[F]=L&E if F<32 else 0
			elif G==9:C[F]=C[H]+C[I]+K&E if F<32 else 0
			elif G==10:C[F]=C[H]+I&E
			elif G==11:C[F]=C[H]-I&E
			elif G==12:S,T=C[H],C[I];K=1 if S>=T else 0;C[F]=S-T&E if F<32 else 0
			elif G==13:L=C[H]+(C[I]^E)+K;K=1 if L>E else 0;C[F]=L&E if F<32 else 0
			elif G==14:K=1 if C[F]>=H else 0
			elif G==15:
				if K==0:O=F
			elif G==16:
				if C[F]!=0:O=H
			elif G==17:C[F]=C[H]if K else C[I]
			elif G==18:J=M[I];C[F]=J[Q];C[H]=J[Q+1]
			elif G==19:L=C[H]+C[I]+K;K=1 if L>E else 0;C[F]=L&E if F<32 else 0
		assert R<=FT;return M[17]
	def Bw(A,B):
		F=[0]*8;D=0
		for E in C(8):
			G=A[E]-B[E]-D
			if G<0:F[E]=G+(1<<64);D=1
			else:F[E]=G;D=0
		return F,D
	def Ae(X):return[X[A]>>1|(X[A+1]&1)<<63 for A in C(7)]+[X[7]>>1]
	def FW(U_in,V_in):
		A=U_in[:];B=V_in[:]
		if not A1(A!=0 for A in B):return A,0
		C=0;F=0;E=0
		while b:
			C+=1
			if C>1024 or E>512:return I,C
			if F==0:
				if B[0]&1==0:
					B=Ae(B)
					if not A1(A!=0 for A in B):return I,C
				else:
					E+=1;D,G=Bw(B,A)
					if not G:
						B=Ae(D)
						if not A1(A!=0 for A in B):return A if E<=512 else I,C
					else:
						D,H=Bw(A,B)
						if H:return I,C
						A=Ae(D)
						if not A1(A!=0 for A in A):return I,C
						F=1
			elif A[0]&1==0:
				A=Ae(A)
				if not A1(A!=0 for A in A):return I,C
			else:
				E+=1;D,G=Bw(A,B)
				if not G:
					A=Ae(D)
					if not A1(A!=0 for A in A):return B if E<=512 else I,C
				else:
					D,H=Bw(B,A)
					if H:return I,C
					B=Ae(D)
					if not A1(A!=0 for A in B):return I,C
					F=0
	def HI(N_odd_L,g_L):
		L=DK(g_L[0]);B=N_odd_L[:];I=[0]*8
		for A in C(8):
			J=Ad(B[A]*L);I[A]=J;K=0;F=0
			for D in C(8-A):
				M,N=HF(J,g_L[D]);G=M+K;K=N+(G>>64);G&=E;H=B[A+D]-G-F
				if H<0:B[A+D]=H+(1<<64);F=1
				else:B[A+D]=H;F=0
			if B[A]!=0:return
		return I
	AR=0;Af=0;FX=M._primes_upto(64);FY=1
	for A9 in FX:FY*=A9
	BF,AS=1,1
	while BF+AS<1<<512:BF,AS=AS,BF+AS
	AG,HJ=(AS,BF)if AS&1 else(BF,AS);HK=[1<<480,1<<511,3**302,2**199*3**120*5**40*1000000007,(1<<479)-1,(1<<512)-2,AG,AG*2 if AG*2<1<<512 else AG-1]+[L.randrange(1<<470,1<<512)for A in C(56)]
	for FZ in HK:
		BG=HG(AP(FZ,8));DO=Bu(BG)
		if DO&1!=1:AR+=1;continue
		HL=FY%DO
		if DO==1:Fa=1
		else:
			HM=Ad(-DK(BG[0]));Bx=AP(HL,8)
			for k in C(9):Bx=FV(Bx,Bx,BG,HM)
			Fb,DP=FW(BG,Bx)
			if DP>Af:Af=DP
			if Fb is I or DP>1024:AR+=1;continue
			Fc=HI(BG,Fb)
			if Fc is I:AR+=1;continue
			Fa=Bu(Fc)
		DQ=FZ
		for A9 in FX:
			while DQ%A9==0:DQ//=A9
		if Fa!=DQ:AR+=1
	for(Fd,Fe)in((AG,0),(AG,AG),(AG,HJ),((1<<512)-1,(1<<512)-3),((1<<511)+1,1),((1<<512)-1,1<<511),(((1<<255)-19)*((1<<255)-31),((1<<255)-19)*((1<<255)-101))):
		Ff,DR=FW(AP(Fd,8),AP(Fe,8))
		if DR>Af:Af=DR
		if Ff is I or DR>1024 or Bu(Ff)!=A2.gcd(Fd,Fe):AR+=1
	HN=Dk,Dj,Di,CL,Dt,Ds,Dr,Dq,Dp,Do,Dn,Dm,Dl,CM,Dh,Ar,CK,CJ,CI,Dg,Df,De,Dd,CH,CG,Dc,Db;HO=AL(A.get(B,0)>0 for B in HN)and(A.get(Ar)==A.get(Dg)==1 and A.get(CK)==A.get(Df)==26 and A.get(CJ)==A.get(De)==17 and A.get(CI)==A.get(Dd)==9 and A.get(CH)==A.get(CG)==1);HP=8*A.get(Dk,0)+A.get(Dj,0)+8*A.get(Di,0)+10;HQ=A.get(CL,0)+2+9*FT
	for(DS,Fg,Fh)in(((1<<512)-1,(1<<512)-2,(1<<512)-2),((1<<512)-3,(1<<512)-4,(1<<512)-4),((1<<511)+1,1<<511,1<<511)):
		Fi=AP(DS,8);HR=Ad(-DK(Fi[0]));HS=Bu(FV(AP(Fg,8),AP(Fh,8),Fi,HR))
		if HS!=Fg*Fh*K(1<<512,-1,DS)%DS:AR+=1
	Fj=H(A.get(Ar,0)+A.get(CK,0),A.get(Ar,0)+9+A.get(CJ,0),A.get(Ar,0)+A.get(CI,0));HT=A.get(Dh,0)+512*Fj+512*(A.get(Ar,0)+A.get(CI,0))+H(A.get(CH,0),A.get(CG,0))+1;HU=A.get(CL,0)+8*A.get(Dc,0)+36*A.get(Db,0)+20;Fk=HP+HQ+HT+HU;Fl=HO and AR==0 and Af<=1024 and Fk<=M.C_SRT_G_LEAF
	def DT(L):
		A=0
		for B in C(D(L)-1,-1,-1):A=A<<64|L[B]
		return A
	def HV(A,B):
		K,H=D(A),D(B);F=[0]*(K+H)
		for G in C(K):
			M=A[G];I=0
			for J in C(H):L=M*B[J]+F[G+J]+I;F[G+J]=L&E;I=L>>64
			F[G+H]=I
		return F
	def Fm(A,B):
		I=H(D(A),D(B));F=[0]*(I+1);J=0
		for G in C(I):K=(A[G]if G<D(A)else 0)+(B[G]if G<D(B)else 0)+J;F[G]=K&E;J=K>>64
		F[I]=J
		while D(F)>1 and F[-1]==0:F.pop()
		return F
	def BH(A,B):
		E=[0]*D(A);G=0
		for F in C(D(A)):
			H=A[F]-(B[F]if F<D(B)else 0)-G
			if H<0:E[F]=H+(1<<64);G=1
			else:E[F]=H;G=0
		assert G==0
		while D(E)>1 and E[-1]==0:E.pop()
		return E
	def Fn(A,B):
		E,F=D(A),D(B)
		while E>0 and A[E-1]==0:E-=1
		while F>0 and B[F-1]==0:F-=1
		if E!=F:return 1 if E>F else-1
		for G in C(E-1,-1,-1):
			if A[G]!=B[G]:return 1 if A[G]>B[G]else-1
		return 0
	def By(A,B):
		Q=H(D(A),D(B))
		if Q<=16:return HV(A,B)
		F=Q//2;G,I=A[:F],A[F:];J,K=B[:F],B[F:];R=By(G,J);S=By(I,K);T=Fn(I,G);U=Fn(K,J);V=BH(I,G)if T>=0 else BH(G,I);W=BH(K,J)if U>=0 else BH(J,K);assert D(V)<=H(D(G),D(I))and D(W)<=H(D(J),D(K));X=By(V,W);Y=Fm(R,S);a=BH(Y,X)if T*U>=0 else Fm(Y,X);C=[0]*(D(A)+D(B))
		for(N,Z)in((0,R),(F,a),(2*F,S)):
			L=0
			for(P,b)in f(Z):
				if N+P<D(C):M=C[N+P]+b+L;C[N+P]=M&E;L=M>>64
			O=N+D(Z)
			while L and O<D(C):M=C[O]+L;C[O]=M&E;L=M>>64;O+=1
		return C
	DU=0
	for DV in C(200):
		Bz=(4,8,12,16,20,24,32,48,64)[DV%9];Fo=[E]*Bz if DV<9 else[L.randrange(1<<64)for A in C(Bz)];Fp=[E]*Bz if DV<9 else[L.randrange(1<<64)for A in C(Bz)];HW=DT(By(Fo,Fp));HX=DT(Fo)*DT(Fp)
		if HW!=HX:DU+=1
	DW=A.get('mul4_sb',-1);Fq=DU==0 and DW==105 and DW<=F(M._kar_sb(4));t=Fu(M,A,L);Fr=t[AI];AT=Fv(M,Am);Fs=AT[AI];DX=verify_ls64_kernels(Am,full=b);HY=Dz[AI]and CO==0 and CP==0 and E6<=M.OP[Da]and r==0 and CS==128 and Ci==0 and FC and F5 and D8==0 and FH and FQ and Fl and Fq and Fr and Fs and DX[AI];return g(ok=HY,ls64_kernels_ok=DX[AI],ls64_kernels=DX,adic3_exact=Dz,ntt3_split_proto_errs=CO,ctail_lazy_errs=CP,ctail_lazy_ops=E6,ctail_budget=M.OP[Da],bfi_b2_errs=r,bfi_b2_cases=CS,b2_prefix_mult=G(G7,4),b2_active_ks=Au,delta_b1_errs=Ci,ng_diff_ub_bits=G(EW,6),u8_scale=O,u8_thr_max=Co,u8_init_min=EY,u8_max_val=EZ,ret2d_m_margin_bits=G(q['m_margin'],6),ret2d_rg_marg_err=G(Ea,8),ret2d_sf_marg_err=G(Eb,8),ret2d_per_prime_errs=Bh,ret2d_mc_ok=Er,ret2d_mc_emp_rg=G(Bj,4),ret2d_mc_mod_rg=G(Ep,4),ret2d_mc_emp_sf=G(Bk,4),ret2d_mc_mod_sf=G(Eq,4),exact_w2d_ok=F5,exact_w2d_bstep=s[CD],exact_w2d_W_max=s['W_MAX'],exact_w2d_pad_bits=G(s['pad'],4),exact_w2d_rg_marg_err=G(Et,8),exact_w2d_sf_marg_err=G(Eu,8),exact_w2d_wp_errs=Cw,exact_w2d_bstep_sens_ok=F4,exact_w2d_rg468_b05=G(Cu,6),exact_w2d_rg468_b10=G(Ev,6),exact_w2d_sf468_b05=G(Ct,10),exact_w2d_sf468_b10=G(Cv,10),exact_w2d_mc_bins_ok=Cx,exact_w2d_mc_emp_rg_mean=G(Cy/8.,4),exact_w2d_mc_mod_rg_mean=G(Cz/8.,4),exact_w2d_mc_emp_sf_mean=G(C_/8.,4),exact_w2d_mc_mod_sf_mean=G(D0/8.,4),rho_tail_ok=Eh,rho_335=f"{Ef:.6e}",rho_400=f"{Eg:.6e}",rot_tab_2s_errs=Bo,step1_tab_8192_inv_errs=D4,sf_uses_survivor_upper_ok=FB,u16_range_ok=FC,scan8_u16_errs=D8,b1_delta_ops_ok=FH,boot_df_tree_ok=FQ,boot_df_stack_ratio=G(BE/Bt,4),boot_df_peak_ratio=G(HE,4),boot_df_prod_peak_log2=G(log2(BB),4),boot_kar_ntt3_live_peak_ratio=G(Br[0]/512,4),ntt3_crt_no_ovf=FL,boot_full_tree_ratio=G(DI/Bt,2),srt_g_leaf_ok=Fl,srt_g_leaf_9sq_wc_ops=F(Fk),srt_g_leaf_budget=M.C_SRT_G_LEAF,bingcd8_max_iters=Af,bingcd8_iter_wc_ops=Fj,mul_kar_sb_ok=Fq,mul_kar_sb_errs=DU,mul4_sb_ops=DW,v37_ntt_ok=Fr,v37_r4_inner=t['r4_in'],v37_r4_hoist_x2=t['r4_ho'],v37_r3=t['r3'],v37_r5=t['r5'],v37_r4_blend=t['c_bl'],v37_r3_lin=t['c_r3'],v37_r5_lin=t['c_r5'],v37_bf_errs=t[Dx],v37_conv_errs=t[Dx]if 0 else t['conv_errs'],v39_emit8_ok=Fs,v39_emit9_only_ok=AT['emit9_only_ok'],v39_b_init_weierstrass_bits=AT['b_init_weierstrass_bits'],v39_b_init_naive_bits=AT['b_init_naive_bits'],v39_emit8_b1cpu_errs=AT['cpu_errs'],v39_max_rows_per_Cs=AT['max_rows'],v39_skew_e0_ok=AT['skew_e0_ok'],v40_descent_ok=b,v40_descent=g(status='not_run',how_to_run={'part':'diagnostics'}))
def Fu(M,segs,rng):
	A0='ntt3_crt_garner';A2='ntt2_crt_garner';r='ntt_pwise_mont';L=segs;N=rng;E=(1<<64)-1;AJ,u,A3,AK,AM,A4,AN,A5=L.get('r4_4clamp_inner_tw',-1),L.get('r4_4clamp_hoist_tw_x2',-1),L.get('r4_4clamp_hoist_tw_x4',-1),L.get('r4_4clamp_hoist_tw_x8',-1),L.get('r4_4clamp_hoist_tw_x16',-1),L.get('r4_s0',-1),L.get('r4_s0_x2',-1),L.get('r2_s0_x2',-1);AO,AP,A_,AQ,AR,AS,AT=L.get('r4_noclamp_hoist_tw_x2',-1),L.get('r4_noclamp_hoist_tw_x4',-1),L.get('r4_noclamp_hoist_tw_x8',-1),L.get('r4_noclamp_hoist_tw_x16',-1),L.get('r4_s0_signed_x4',-1),L.get('r2_s0_fwd_ls64',-1),L.get('r2_s0_inv_ls64',-1);B0,B1,s,t=L.get('r3_shoup_bfly',-1),L.get('r5_shoup_bfly',-1),L.get('r3_shoup_signed',-1),L.get('r5_shoup_signed',-1);B2=max(9.*AN/16.,(9.*A5/4.+2.*(9.*u/16.))/3.,9.*A3/32.);B3=9.*AR/32.;B4=(3.*(9.*AS/8.)+2.*(9.*AT/8.))/5.;A8=9.*AM/128.;A9=9.*AQ/128.;AU=max([(A8+A9)/2.]+[(2.*B3+2.*(9.*AP/32.)+J(2.*(A8 if A%2==0 else A9)for A in C(2,A//2)))/A if A%2==0 else(B4+2.*(9.*AO/16.)+2.*(9.*AK/64.)+J(2.*(A9 if A%2==1 else A8)for A in C(3,(A-1)//2+1)))/A for A in C(5,54)])
	def AV(n):
		if n<2:return T
		for D in(2,3,5,7,11,13,17,19,23,29,31,37):
			if n==D:return b
			if n%D==0:return T
		B,E=n-1,0
		while B&1==0:B>>=1;E+=1
		for F in(2,3,5,7,11,13,17,19,23,29,31,37):
			A=K(F,B,n)
			if A in(1,n-1):continue
			for G in C(E-1):
				A=A*A%n
				if A==n-1:break
			else:return T
		return b
	def B5(p):
		F,C,A=p-1,set(),p-1
		for D in(2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61):
			while A%D==0:C.add(D);A//=D
		B=67
		while B*B<=A:
			while A%B==0:C.add(B);A//=B
			B+=2
		if A>1:C.add(A)
		E=2
		while A1(K(E,F//A,p)==1 for A in C):E+=1
		return E
	def AW(v,w,wp,p):return v*w-(v*wp>>64)*p&E
	def w(x,p2):return x-p2 if x>=p2 else x
	def AA(x,ri,p):return x-(x*ri>>64)*p
	def O(x,w,p):
		if w>p//2:w-=p
		A=(w*(1<<64)+p//2)//p;return x*w-(x*A>>64)*p
	def AY(a,ws,J,Jp,p):I=((1<<64)+p//2)//p;A=AA(a[0],I,p);B=O(a[1],ws[0],p);C=O(a[2],-ws[1]%p,p);D=O(a[3],-ws[2]%p,p);E,F=A-C,A+C;G,H=B-D,O(B+D,J,p);return E+G,F+H,E-G,F-H
	def AZ(a,ws,c1,c1p,c2v,c2p,p):G=((1<<64)+p//2)//p;A=AA(a[0],G,p);B=O(a[1],ws[0],p);C=O(a[2],ws[1],p);D=B+C;H=O(D,c1,p);E=O(B-C,c2v,p);F=A+H;return A+D,F+E,F-E
	def Aa(w3,p):A=(p+1)//2;B=(p-A)%p;C=(w3-w3*w3%p)*A%p;return B,0,C,0
	def Ab(w5,p):A=w5;C=A*A%p;D=C*A%p;F=D*A%p;B=(p+1)//2;G=B*B%p;I=-G%p;J=(A+F-C-D)*G%p;H=(A-F)*B%p;E=(C-D)*B%p;K,L,M=E,(H-E)%p,-(H+E)%p;return X((A,0)for A in(I,J,K,L,M))
	def Ac(a,ws,cs,p):R=((1<<64)+p//2)//p;(S,B),(T,B),(U,B),(V,B),(W,B)=cs;D=AA(a[0],R,p);A=[O(a[A+1],ws[A],p)for A in C(4)];E,F=A[0]+A[3],A[1]+A[2];G,H=A[0]-A[3],A[1]-A[2];I=E+F;J=D+O(I,S,p);K=O(E-F,T,p);L,M=J+K,J-K;N=O(G+H,U,p);P,Q=N+O(G,V,p),N+O(H,W,p);return D+I,L+P,M+Q,M-Q,L-P
	U,S=M.NTT2_52_PRIMES;B6=AL(AV(A)and(A-1)%(1<<53)==0 and 62*A<10*(1<<63)for A in M.NTT3_PRIMES)and AL(AV(A)and(A-1)%(15*(1<<40))==0 and 62*A<10*(1<<63)for A in M.NTT2_52_PRIMES)and U*S>(1<<18)*((1<<50)-1)**2*3;AB={A:B5(A)for A in M.NTT3_PRIMES+M.NTT2_52_PRIMES};f=0
	for A in M.NTT3_PRIMES+M.NTT2_52_PRIMES:
		Ad,AC=4*A,AB[A];a=K(AC,(A-1)//4,A);Ae=(a<<64)//A;W=int(5.8*A)
		for c in C(516):
			Y=[W if c>>A&1 else-W for A in C(4)]if c<16 else[N.randrange(-W,W)for A in C(4)];i=[N.randrange(A)for B in C(3)];R=AY(Y,i,a,Ae,A);F=[Y[0]%A]+[Y[B+1]*i[B]%A for B in C(3)]
			if H(V(A)for A in R)>=36*A//10 or[B%A for B in R]!=[(F[0]+F[2]+F[1]+F[3])%A,(F[0]-F[2]+a*(F[1]-F[3]))%A,(F[0]+F[2]-F[1]-F[3])%A,(F[0]-F[2]-a*(F[1]-F[3]))%A]:f+=1
			v=[N.randrange(A)for B in C(3)];Af,Ag,Ah=O(R[1],v[0],A),O(R[2],-v[1]%A,A),O(R[3],-v[2]%A,A);Ai,Aj,Ak,Al=R[0]-Ag,R[0]+Ag,Af-Ah,O(Af+Ah,a,A);Am=Ai+Ak,Aj+Al,Ai-Ak,Aj-Al;P=[R[0]%A]+[R[B+1]*v[B]%A for B in C(3)]
			if H(V(A)for A in Am)>=59*A//10 or[B%A for B in Am]!=[(P[0]+P[2]+P[1]+P[3])%A,(P[0]-P[2]+a*(P[1]-P[3]))%A,(P[0]+P[2]-P[1]-P[3])%A,(P[0]-P[2]-a*(P[1]-P[3]))%A]:f+=1
			B=[2*A-1 if c>>B&1 else 0 for B in C(4)]if c<16 else[N.randrange(2*A)for B in C(4)];An,Ao,Ap,Aq=w(B[0]+B[2],2*A),w(B[0]+2*A-B[2],2*A),w(B[1]+B[3],2*A),AW(B[1]+2*A-B[3],a,Ae,A);Ar=An+Ap,Ao+Aq,An+2*A-Ap,Ao+2*A-Aq
			if H(Ar)>=Ad or[B%A for B in Ar]!=[(B[0]+B[2]+B[1]+B[3])%A,(B[0]-B[2]+a*(B[1]-B[3]))%A,(B[0]+B[2]-B[1]-B[3])%A,(B[0]-B[2]-a*(B[1]-B[3]))%A]:f+=1
			As=B[0]+B[1],B[0]+2*A-B[1],B[2]+B[3],B[2]+2*A-B[3]
			if H(As)>=Ad or[B%A for B in As]!=[(B[0]+B[1])%A,(B[0]-B[1])%A,(B[2]+B[3])%A,(B[2]-B[3])%A]:f+=1
		if(A-1)%3==0:
			m=K(AC,(A-1)//3,A);B7=Aa(m,A)
			for c in C(258):
				Y=[W if c>>A&1 else-W for A in C(3)]if c<8 else[N.randrange(-W,W)for A in C(3)];i=[N.randrange(A)for B in C(2)];R=AZ(Y,i,*B7,A);F=[Y[0]%A]+[Y[B+1]*i[B]%A for B in C(2)]
				if H(V(A)for A in R)>=4*A or[B%A for B in R]!=[(F[0]+F[1]+F[2])%A,(F[0]+m*F[1]+m*m*F[2])%A,(F[0]+m*m*F[1]+m*F[2])%A]:f+=1
		if(A-1)%5==0:
			At=K(AC,(A-1)//5,A);B8=Ab(At,A)
			for c in C(282):
				Y=[W if c>>A&1 else-W for A in C(5)]if c<32 else[N.randrange(-W,W)for A in C(5)];i=[N.randrange(A)for B in C(4)];R=Ac(Y,i,B8,A);F=[Y[0]%A]+[Y[B+1]*i[B]%A for B in C(4)]
				if H(V(A)for A in R)>=58*A//10 or[B%A for B in R]!=[J(F[B]*K(At,D*B,A)for B in C(5))%A for D in C(5)]:f+=1
	def e(a,p,inv=T):
		B=D(a);A=K(AB[p],(p-1)//B,p)
		if inv:A=K(A,p-2,p)
		def N(v,ws):
			B=D(v)
			if B==1:return[v[0]]
			A=5 if B%5==0 else 3 if B%3==0 else 4 if B%4==0 else 2;L=B//A;O=[N(v[B::A],K(ws,A,p))for B in C(A)];P=[0]*B;E=1;H=K(ws,L,p);T=Aa(H,p)if A==3 else I;U=Ab(H,p)if A==5 else I;V=(H<<64)//p if A==4 else 0
			for M in C(L):
				F=[E]
				for W in C(A-2):F.append(F[-1]*E%p)
				G=[O[B][M]%p if A in(2,3,5)else O[B][M]for B in C(A)]
				if A==5:J=Ac(G,F,U,p)
				elif A==3:J=AZ(G,F,*T,p)
				elif A==4:J=AY(G,F,H,V,p)
				else:Q,R=w(G[0],2*p),AW(G[1],E,(E<<64)//p,p);J=Q+R,Q+2*p-R
				for S in C(A):P[M+S*L]=J[S]
				E=E*ws%p
			return P
		E=N([A%p for A in a],A)
		if inv:F=K(B,p-2,p);return[A*F%p for A in E]
		return[A%p for A in E]
	x=0;B9=K(U,S-2,S);d=1<<50
	for Z in(12,20,24,30,48,60):
		l=Z//2
		for Au in(0,1):
			n=([d-1]*l if Au==0 else[N.randrange(d)for A in C(l)])+[0]*(Z-l);p=([d-1]*l if Au==0 else[N.randrange(d)for A in C(l)])+[0]*(Z-l);Av=e([A*B%U for(A,B)in h(e(n,U),e(p,U))],U,b);BA=e([A*B%S for(A,B)in h(e(n,S),e(p,S))],S,b);AE=AG=0
			for y in C(Z):Aw=Av[y]+U*((BA[y]-Av[y])*B9%S)+AG;AE|=(Aw&d-1)<<50*y;AG=Aw>>50
			AE|=AG<<50*Z
			if AE!=J(n[A]<<50*A for A in C(l))*J(p[A]<<50*A for A in C(l)):x+=1
	for A in M.NTT3_PRIMES:
		for Z in(16,32):
			n,p=[N.randrange(A)for B in C(Z)],[N.randrange(A)for B in C(Z)];BB=e([B*C%A for(B,C)in h(e(n,A),e(p,A))],A,b)
			if BB!=[J(n[A]*p[(B-A)%Z]for A in C(Z))%A for B in C(Z)]:x+=1
	def BC(kp):
		i={};Z=I;l=0;n=[]
		for x in A7.ko(kp):
			L=x.strip()
			if L.startswith(_p):Z=L.split()[1];i.setdefault(Z,[]);continue
			if L.startswith(AF):Z=I;continue
			if Z not in(r,A2,A0):continue
			L=x.split(AH,1)[0].strip()
			if not L:continue
			if L.startswith(C5):l=Q(L.split()[1]);n=[];continue
			if L==AX:i[Z].extend(n*l);l=0;continue
			(n if l else i[Z]).append(L)
		def H(v):v&=E;return v-(1<<64)if v>=1<<63 else v
		def c(sn,rg,mm):
			J=mm;Z=i[sn];d={A[:-1]:B for(B,A)in AD(Z)if A.endswith(j)};b=[I if A.endswith(j)else[A for A in A.replace('[',' ').replace(']',' ').replace(',',' ').split()if A]for A in Z];R=[0]*32
			for(e,f)in rg.items():R[e]=f&E
			B=lambda t_:0 if t_==C0 else R[Q(t_[1:])]
			def D(t_,v_):
				if t_!=C0:R[Q(t_[1:])]=v_&E
			W=a=P=X=T;S=0;c=0;g=k(b)
			while S<g:
				A=b[S];S+=1
				if A is I:continue
				c+=1;C=A[0]
				if C=='ldr':F=B(A[2]);D(A[1],J[F]);D(A[2],F+Q(A[3][1:]))
				elif C==C4:
					if k(A)==5 and'],'in Z[S-1]:F=B(A[3]);D(A[1],J[F]);D(A[2],J[F+8]);D(A[3],F+Q(A[4][1:]))
					else:F=B(A[3])+(Q(A[4][1:])if k(A)==5 else 0);D(A[1],J[F]);D(A[2],J[F+8])
				elif C==BI:F=B(A[3]);J[F]=B(A[1]);J[F+8]=B(A[2]);D(A[3],F+Q(A[4][1:]))
				elif C=='str':F=B(A[2]);J[F]=B(A[1]);D(A[2],F+Q(A[3][1:]))
				elif C in(_B,'st64b'):
					F=B(A[2]);K=Q(A[1][1:]);h=Q(A[2][1:]);assert F&63==0 and K%2==0 and 0<=K<=22 and not K<=h<K+8 and not K<=18<K+8
					for Y in range(8):
						if C==_B:R[K+Y]=J[F+8*Y]&E
						else:J[F+8*Y]=R[K+Y]&E
				elif C=='add':D(A[1],B(A[2])+(Q(A[3][1:])if A[3].startswith(_A)else B(A[3])))
				elif C=='sub':D(A[1],B(A[2])-B(A[3]))
				elif C in('adds',_n):L,M=B(A[2]),B(A[3]);N=L+M+(1 if C==_n and P else 0);G=N&E;D(A[1],G);W=G>>63==1;a=G==0;P=N>=1<<64;O,U,V=H(L),H(M),H(G);X=(O>=0)==(U>=0)and(V>=0)!=(O>=0)
				elif C=='subs':L,M=B(A[2]),B(A[3]);N=L+(~M&E)+1;G=N&E;D(A[1],G);W=G>>63==1;a=G==0;P=N>=1<<64;O,U,V=H(L),H(M),H(G);X=(O>=0)!=(U>=0)and(V>=0)!=(O>=0)
				elif C=='cmp':L=B(A[1]);M=Q(A[2][1:])if A[2].startswith(_A)else B(A[2]);N=L+(~M&E)+1;G=N&E;W=G>>63==1;a=G==0;P=N>=1<<64;O,U,V=H(L),H(M),H(G);X=(O>=0)!=(U>=0)and(V>=0)!=(O>=0)
				elif C==B_:D(A[1],B(A[2])+B(A[3])+(1 if P else 0))
				elif C=='csel':D(A[1],B(A[2])if(W!=X if A[4]=='lt'else P)else B(A[3]))
				elif C=='and':D(A[1],B(A[2])&B(A[3]))
				elif C=='lsr':D(A[1],B(A[2])>>Q(A[3][1:]))
				elif C=='extr':D(A[1],(B(A[2])<<64|B(A[3]))>>Q(A[4][1:]))
				elif C==_k:D(A[1],B(A[2])*B(A[3]))
				elif C=='umulh':D(A[1],B(A[2])*B(A[3])>>64)
				elif C=='smulh':D(A[1],H(B(A[2]))*H(B(A[3]))>>64)
				elif C=='msub':D(A[1],B(A[4])-B(A[2])*B(A[3]))
				elif C==A6:
					if not P:S=d[A[1]]
				else:raise o(C)
			return c,R
		def O(vl,pr):B=pr;A=vl;A%=B;A=A-B if A>B//2 else A;return A&E,(A*(1<<64)+B//2)//B&E
		m=0
		for F in M.NTT3_PRIMES+M.NTT2_52_PRIMES:
			e=K(F,-1,1<<64);A8=K(1<<64,-1,F);P=int(5.8*F);y=[-P,-4*F,-F-1,-F,-1,0,1,F-1,F,4*F,P,N.randrange(-P,P)];p=y+[N.randrange(-P,P)for A in C(20)];z=y[::-1]+[N.randrange(-P,P)for A in C(20)];A=k(p);D={}
			for B in C(A):D[8*B]=p[B]&E;D[4096+8*B]=z[B]&E
			c(r,{0:0,1:4096,2:8192,3:8*A,28:F,29:e},D)
			for B in C(A):
				A1=H(D[8192+8*B])
				if(A1-p[B]*z[B]*A8)%F!=0 or V(A1)>=4*F:m+=1
		def a(vc,pr,iv=T):A=pr;D=k(vc);B=K(AB[A],(A-1)//D,A);B=K(B,A-2,A)if iv else B;return[J(vc[C]*K(B,E*C,A)for C in C(D))%A+N.randint(-5,4)*A for E in C(D)]
		A9,AA=O(K(U,-1,S),S)
		for A in(16,32):
			G=A//2
			for f in(0,1):
				g=([d-1]*G if f==0 else[N.randrange(d)for A in C(G)])+[0]*(A-G);h=([d-1]*G if f==0 else[N.randrange(d)for A in C(G)])+[0]*(A-G);R=[]
				for F in(U,S):
					q,s=a(g,F),a(h,F);e=K(F,-1,1<<64);D={}
					for B in C(A):D[8*B]=q[B]&E;D[4096+8*B]=s[B]&E
					c(r,{0:0,1:4096,2:8192,3:8*A,28:F,29:e},D);R.append(a([H(D[8192+8*A])for A in C(A)],F,b))
				t,u=O((1<<64)*K(A,-1,U),U);v,w=O((1<<64)*K(A,-1,S),S);D={}
				for B in C(A):D[8*B]=R[0][B]&E;D[4096+8*B]=R[1][B]&E
				_,A3=c(A2,{0:0,1:4096,2:8192,24:8*A,19:U,20:S,21:t,22:u,23:v,25:w,26:A9,27:AA,28:d-1,11:0,12:0},D)
				if J(D[8192+8*A]<<50*A for A in C(A))+(A3[11]+(A3[12]<<64)<<50*A)!=J(g[A]<<50*A for A in C(G))*J(h[A]<<50*A for A in C(G)):m+=1
		Y,W,X=M.NTT3_PRIMES;AC,AE=O(K(Y,-1,W),W);AG,AI=O(K(Y,-1,X),X);AJ,AK=O(K(W,-1,X),X);A4=Y*W
		for A in(16,32):
			G=A//2
			for f in(0,1):
				g=([E]*G if f==0 else[N.randrange(1<<64)for A in C(G)])+[0]*(A-G);h=([E]*G if f==0 else[N.randrange(1<<64)for A in C(G)])+[0]*(A-G);R=[]
				for F in(Y,W,X):
					q,s=a(g,F),a(h,F);e=K(F,-1,1<<64);D={}
					for B in C(A):D[8*B]=q[B]&E;D[4096+8*B]=s[B]&E
					c(r,{0:0,1:4096,2:8192,3:8*A,28:F,29:e},D);R.append(a([H(D[8192+8*A])for A in C(A)],F,b))
				t,u=O((1<<64)*K(A,-1,Y),Y);v,w=O((1<<64)*K(A,-1,W),W);AL,AM=O((1<<64)*K(A,-1,X),X);D={}
				for B in C(A):D[8*B]=R[0][B]&E;D[4096+8*B]=R[1][B]&E;D[8192+8*B]=R[2][B]&E
				for(AN,AO)in AD((t,u,v,w,AL,AM)):D[16384+8*AN]=AO&E
				_,A5=c(A0,{0:0,1:4096,2:8192,3:12288,17:8*A,14:16384,19:Y,20:W,21:X,22:AC,23:AE,25:AG,26:AI,27:AJ,28:AK,29:A4&E,30:A4>>64,12:0,13:0},D)
				if J(D[12288+8*A]<<64*A for A in C(A))+(A5[12]+(A5[13]<<64)<<64*A)!=J(g[A]<<64*A for A in C(G))*J(h[A]<<64*A for A in C(G)):m+=1
		return m
	AI,Ax,Ay=L.get(r,-1),L.get(A2,-1),L.get(A0,-1);z=3.*AI/8.+Ay+12.;q=2.*AI/8.+Ax/2.+4.;Az=BC(Path(__file__).resolve().parent/DY);BD=AJ==35 and u==54 and A3==106 and AK==200 and AM==398 and AO==50 and AP==98 and A_==184 and AQ==366 and AR==84 and AS==13 and AT==29 and A4==27 and AN==52 and A5==12 and 9.*A4/8.<=30.5 and B0==36 and B1==93 and s==30 and t==67 and B2<=29.85 and AU<=26.87 and 9.*u/16.<=30.5 and AI==48 and Ax==63 and Ay==61 and z<=91. and z+9.*s/3.<=181. and z+9.*t/5.<=212. and q<=48. and q+6.*s/3.<=108. and q+6.*t/5.<=129. and Az==0 and B6 and f==0 and x==0;return g(ok=BD,r4_in=AJ,r4_ho=u,r4_ho_x4=A3,r4_s0=A4,r2_s0=A5,r3=s,r5=t,c_bl=G(AU,4),c_le3=G(z,2),c_le2=G(q,2),lin_emu_errs=Az,c_r3=G(q+6.*s/3.,2),c_r5=G(q+6.*t/5.,2),bf_errs=f,conv_errs=x)
def Fv(M,kernels_path):
	P='checks';Q='emit9_step1';R='max_rows_per_Cs';J='emit9_last';import stor_bound as A,v20_lat_b2 as S,v25_verify as r;from fractions import Fraction as U;X=M.verify_exhaustive_fd(R2=5e1);i=U(3,100000);B=A.main();Y=S.EMIT8_P_MIN==1<<40 and S.EMIT8_P_MAX==1<<64 and B[R]==1 and B['skew_stride_bytes']==65536 and B['epoch_buf_bytes']==65536 and B[P]['dummy_arena_ok']and A.N_SC==1+A.Ha_EXACT;Z=M.load_data()[DZ];a=Z['GA'][0][0]/3.;k=min(V((M.U_BN254+1)*complex(A,B)+2)for(A,B)in Z['EMB_W']);c=1.00003*A5(A.R_A_MAX)**2*A5(A.QA_MAX+A.DELTA)/a;l=1.00003*756.**2*A5(A.QB_MAX+A.DELTA)/a;m=4./(c*c);H=l/(k*m);d=2.*(-log(1.-H)/W);K=6.*(-log(1.-H)/W);e=H<.0004 and d<.0012 and K<.0035 and K<.004;C={};E=I;L=[];N=T
	for f in A7.ko(kernels_path):
		O=f.strip()
		if O.startswith(AA):E=O.split()[1];N=T;continue
		if O.startswith(AJ):
			if E==J:N=b
			E=I;continue
		F=f.split(AH,1)[0].strip()
		if not F or F.endswith(j)or F.startswith('.'):continue
		if N and D(L)<2:L.append(F)
		if E in(AP,AO,Q,'emit9_step2','emit9_step3',J):C.setdefault(E,[]).append(F)
	n=L==['b.pl .Lk0_top','b .Ltop_2'];s=C.get(AP,[]);o=C.get(AO,[]);p=C.get(Q,[]);h=0 if D(p)==6 and D(C.get(J,[]))==4 and n and D(o)==2 else 1;q=X[AI]and U(str(X['eps_G_hi']))<i and B[AI]and Y and e and h==0;return g(ok=q,emit9_only_ok=Y,b_init_weierstrass_bits=G(d,6),b_init_naive_bits=G(K,6),b_init_rmax=G(H,8),b_init_pad_ok=e,cpu_errs=h,max_rows=B[R],skew_e0_ok=B[P]['emitter_lt_2_64'])
def verify_ls64_kernels(kernels_path,full=T):
	v='desc_zero16';p=_C;w='b1_apply';q='emit8_apply';x='lat_apply';V='little';AC=x,q,w,Aj,C8,Ai,C7,Ah,A3,Ag,AU,v,p;e={};h=I;l=I;AD=0;r=[];AE=I;AF=[];A0=T;A2=0
	for AG in A7.ko(kernels_path):
		z=AG.strip()
		if z=='.arch armv8.7-a+ls64':A0=b;continue
		if z.startswith(AA):h=z.split()[1];e.setdefault(h,[]);continue
		if z.startswith(AJ):h=I;continue
		if h not in AC:continue
		W=AG.split(AH,1)[0].strip()
		if not W:continue
		if W.startswith(C5):l='r';AD=F(W.split()[1]);r=[];continue
		if W.startswith('.irp '):l='i';AI=W[5:].split(',');AE=AI[0].strip();AF=[A.strip()for A in AI[1:]];r=[];continue
		if W==AX:
			if l=='r':e[h].extend(r*AD)
			elif l=='i':
				for AS in AF:e[h].extend(A.replace('\\'+AE,AS)for A in r)
			l=I;continue
		(r if l else e[h]).append(W)
	for AT in AC:
		for W in e.get(AT,[]):
			if not W.endswith(j)and(W.split()[0]in('bl','blr')or A1(A in W for A in('x18','w18',' v0',' v1',' q0',' d0',' z0'))):A2+=1
	AK={B:([[A for A in A.replace('[',y).replace(']',y).replace(U,y).split()if A]if not A.endswith(j)else I for A in A],{A[B][:-1]:B for B in C(D(A))if A[B].endswith(j)})for(B,A)in e.items()}
	def O(sn,rg,mb,so=I,pc0=0):
		K=mb;S=e[sn];a,O=AK[sn];B=[0]*32;U=D(S)
		for(L,b)in rg.items():B[L]=b&E
		P=R=T;M=pc0;X=0
		while M<U:
			if so and S[M]==so:break
			A=a[M];M+=1
			if A is I:continue
			X+=1;H=A[0]
			if H==_B:
				J,N=F(A[1][1:]),F(A[2][1:]);G=B[N]
				if G&63 or J&1 or J>22 or N in C(J,J+8):raise o('bad ld64b')
				for L in C(8):B[J+L]=F.from_bytes(K[G+8*L:G+8*L+8],V)
			elif H=='st64b':
				J,N=F(A[1][1:]),F(A[2][1:]);G=B[N]
				if G&63 or J&1 or J>22 or N in C(J,J+8):raise o('bad st64b')
				for L in C(8):K[G+8*L:G+8*L+8]=B[J+L].to_bytes(8,V)
			elif H==CA:G=B[F(A[2][1:])];K[G]=K[G]+(B[F(A[1][1:])]&255)&255
			elif H==CC and D(A)==5:G=B[F(A[3][1:])];B[F(A[1][1:])]=F.from_bytes(K[G:G+8],V);B[F(A[2][1:])]=F.from_bytes(K[G+8:G+16],V);B[F(A[3][1:])]=G+F(A[4][1:])&E
			elif H==BI and D(A)==5:G=B[F(A[3][1:])];K[G:G+8]=B[F(A[1][1:])].to_bytes(8,V);K[G+8:G+16]=B[F(A[2][1:])].to_bytes(8,V);B[F(A[3][1:])]=G+F(A[4][1:])&E
			elif H==BM and D(A)==4:Q=4 if A[1][0]=='w'else 8;G=B[F(A[2][1:])];B[F(A[1][1:])]=F.from_bytes(K[G:G+Q],V);B[F(A[2][1:])]=G+F(A[3][1:])&E
			elif H==C6 and D(A)==4:Q=4 if A[1][0]=='w'else 8;G=B[F(A[2][1:])];K[G:G+Q]=(B[F(A[1][1:])]&(1<<8*Q)-1).to_bytes(Q,V);B[F(A[2][1:])]=G+F(A[3][1:])&E
			elif H==BK:c,N=F(A[1][1:]),F(A[2][1:]);B[c]=B[N]+(F(A[3][1:])if A[3].startswith(_A)else B[F(A[3][1:])]&4294967295 if D(A)==5 and A[4]=='uxtw'else B[F(A[3][1:])]>>F(A[5][1:])if D(A)==6 and A[4]==CB else B[F(A[3][1:])])&E
			elif H==Al:B[F(A[1][1:])]=B[F(A[2][1:])]-B[F(A[3][1:])]&E
			elif H=='orr':B[F(A[1][1:])]=B[F(A[2][1:])]|B[F(A[3][1:])]
			elif H=='tst':P=B[F(A[1][1:])]&B[F(A[2][1:])]==0
			elif H==BL:Y,Z=B[F(A[1][1:])],B[F(A[2][1:])];P=Y==Z;R=Y>=Z
			elif H==C9:
				if not B[F(A[1][1:])]>>F(A[2][1:])&1:M=O[A[3][:-1]if A[3].endswith('f')else A[3]]
			elif H==A6:
				if not R:M=O[A[1]]
			elif H==BJ:
				if R:M=O[A[1]]
			elif H=='b.hi':
				if R and not P:M=O[A[1]]
			elif H=='b.ne':
				if not P:M=O.get(A[1],U)
			elif H==Ak:break
			else:raise o(W)
		return X,B,P
	m=random.Random(20261128);A=A4(131072);J={};N=0;P=1024;H,s,Z=4096,16384,17;A[H:H+2048]=t(m.getrandbits(8)for A in C(2048));R=A4(A[H:H+2048])
	for S in C(P):a=m.randrange(2048);A[s+8*S:s+8*S+8]=(H+a).to_bytes(8,V);R[a]=R[a]+Z&255
	M,L,L=O(x,{19:s,12:s+8*P,20:s+8*P,21:Z},A,'cmp x19, x20');N+=A[H:H+2048]!=R;J[x]=G(M/P,6);i=2048;K,Q=16384,40960;A5=[]
	for S in C(i):a=m.randrange(2048);A[K+8*S:K+8*S+8]=(H+a).to_bytes(8,V);A5.append(H+a)
	R=A4(A[H:H+2048])
	for u in A5:R[u-H]=R[u-H]+Z&255
	M,L,L=O(q,{19:K,12:K+8*i,20:K+8*i,21:Z},A,'sub x14, x20, x19',pc0=AK[q][1]['e8_apply']);N+=A[H:H+2048]!=R;J[q]=G(M/i,6)
	for u in A5:R[u-H]=R[u-H]+Z&255
	M,L,L=O(w,{15:K,12:K+8*i,16:K+8*i,29:Z},A,'sub x10, x16, x15');N+=A[H:H+2048]!=R;J[w]=G(M/i,6);k=65536
	for X in(23,31,P+7):
		n=X>>4<<4;AV=X-n;AL=[m.randint(1,7)for A in C(X)]
		for(S,A8)in f(AL):A[K+4*S:K+4*S+4]=A8.to_bytes(4,V)
		A[Q:Q+4*X]=t(4*X);AM=4-(n>>4&3)&3;AW,AN,L=O(Aj,{15:K,16:K+4*n,25:Q},A,pc0=1+AM*4);AY,L,L=O(C8,{15:AN[15],9:K+4*X,25:AN[25]},A)
		if X==P+7:J[Aj]=G((AW-1)/n,6)
		N+=A[Q:Q+4*X]!=A[K:K+4*X];A[k:k+32768]=t(m.getrandbits(8)for A in C(32768));A9=A4(A[k:k+32768]);AB=0
		for A8 in AL:AB+=A8;A9[AB]=A9[AB]+Z&255
		AZ,AO,L=O(Ai,{19:Q,20:Q+4*n,22:k,21:Z},A,pc0=1+AM*34);Aa,L,L=O(C7,{19:AO[19],9:Q+4*X,22:AO[22],21:Z},A)
		if X==P+7:J[Ai]=G((AZ-1)/n,6)
		N+=A[k:k+32768]!=A9
		if X<=31:N+=AY+Aa-AV*(18./64.+138./64.)>AQ-16.
	for S in C(P):A[K+8*S:K+8*S+8]=m.randrange(2048).to_bytes(8,V)
	M,L,L=O(Ah,{15:K,16:K+8*P,25:Q},A,'tbz x11, #2, .Lcp_s2');N+=A[Q:Q+8*P]!=A[K:K+8*P];J[Ah]=G(M/P,6);R=A4(A[H:H+2048])
	for S in C(P):a=F.from_bytes(A[Q+8*S:Q+8*S+8],V);R[a]=R[a]+Z&255
	M,L,L=O(A3,{22:Q,23:Q+8*P,10:H,19:Z},A);N+=A[H:H+2048]!=R;J[A3]=G(M/P,6);c=8192 if full else 4096;B=8192;AP=37;Ab=AP*72340172838076673;Ac={20:B,28:B+c,**{A:Ab for A in C(8)}};M,L,L=O(Ag,Ac,A);N+=A[B:B+c]!=t([AP])*c;J[Ag]=G((M-1)/c,6);AR={20:B,28:B+c,19:0x8080808080808080};M,Ad,Ae=O(AU,AR,A);N+=Ad[20]!=B+c or not Ae;J[AU]=G((M-1)/c,6)
	for d in(0,63,64,127,511,4095,4096,c-1)if full else(0,64,2047,4095):Af=A[B+d];A[B+d]=128;L,Am,An=O(AU,AR,A);N+=An or Am[20]!=B+(d//4096+1)*4096;A[B+d]=Af
	Y=1024;A[B:B+Y]=t([55])*Y;M,Ao,L=O(v,{0:B,1:B+Y,**{A:0 for A in C(2,10)}},A);N+=A[B:B+Y]!=t(Y)or Ao[0]!=B+Y;J[v]=G(M/Y,6);M,Ap,Aq=O(p,{0:B,1:B+Y,19:0x8080808080808080},A);N+=Ap[0]!=B+Y or not Aq;J[p]=G(M/Y,6)
	for d in(0,1,7,8,63,64,511,Y-1):A[B+d]=128;L,Ar,As=O(p,{0:B,1:B+Y,19:0x8080808080808080},A);N+=As or Ar[0]!=B+(d//256+1)*256;A[B+d]=0
	return g(ok=A0 and A2==0 and N==0 and J[x]<=1.251954 and J[q]<=1.251 and J[w]<=1.251 and J[Aj]<=.281251 and J[Ai]<=2.156251 and J[Ah]<=.531251 and J[A3]<=2.281251 and J[Ag]+J[AU]<=773./4096.+1e-06 and J[v]<=34./1024.+1e-06 and J[p]<=43./256.+1e-06,arch_ls64=A0,isa_violations=A2,errs=N,align_64b_enforced=b,overlap_checked=b,rates=J)