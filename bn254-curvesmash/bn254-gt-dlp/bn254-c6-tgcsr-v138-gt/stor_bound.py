_A=None;r=tuple;o=next;AH=_A;U=all;T=zip;M=round;N=max;K=float;J=int;I=len;H=sum;C=range;import sys;from fractions import Fraction as F;from itertools import product;from math import isqrt,log2;G=[[753729,251243,251243,251244,251242,251244],[251243,1163069,-455913,-455913,517661,517662],[251243,-455913,1163069,189495,189494,-455913],[251244,-455913,189495,1542060,127747,-394165],[251242,517661,189494,127747,1542058,455914],[251244,517662,-455913,-394165,455914,1542060]];S=[[1,0,1,0,1,0],[0,0,-1,0,-1,1],[0,1,-1,0,0,1],[0,0,0,0,-1,0],[0,0,0,0,0,-1],[0,0,0,1,0,0]];G_SC=196608;R_A_MAX=F(364,1);W_A,s=1764,1000;DELTA=F(250,10000);EPS_OR_MAX=F(250,10000);QA_MAX,QB_MAX=F(17,20),F(17,20);O=F(45,100),F(85,100);K_STRIDES=49,52;AW=49;V=1<<48;N_SEC=423;AI=128;SEC_PAD=1+N_SEC*AI;AJ=38;A3=64;Y=1<<27;N_B=1<<16;P=1<<14;q=1<<16;A4=1<<16;A5=1<<57;E8_INNER_SHELLS=64;A6=261,243,228,173,173,173;l=347,323,302,230,230,230;v=r(2*A+1 for A in A6);w=r(2*A+1 for A in l);W=1
for t in v:W*=t
Z=1
for t in w:Z*=t
m=Z;a=1<<52;AK=(1<<37)*8;AL=1<<31;A7=8388608;AM=8*A7;A8=1<<42;y=1<<25;B=8;STAGEB_G_SP=1909;E=50;F_NODE_SP=8316803598542081;E_S2=51;F_NODE_SP_S2=33267214200528652;z=30*(1<<59);A0=56.5;AX,AY,AZ=63.8,62.5,59.5;A=96;X=F(355,113)
def D(q):q=F(q);return F(-((-q.numerator<<A)//q.denominator),1<<A)
def dn(q):q=F(q);return F((q.numerator<<A)//q.denominator,1<<A)
def sqrt_up(q):q=F(q);assert q>=0;C=(q.numerator<<2*A)//q.denominator+1;B=isqrt(C);B+=B*B<C;return F(B,1<<A)
def sqrt_dn(q):q=F(q);return F(isqrt((q.numerator<<2*A)//q.denominator),1<<A)
def det(M):
	M=[[F(A)for A in A]for A in M];B=I(M);D=F(1)
	for A in C(B):
		E=o(B for B in C(A,B)if M[B][A]!=0)
		if E!=A:M[A],M[E]=M[E],M[A];D=-D
		D*=M[A][A]
		for G in C(A+1,B):H=M[G][A]/M[A][A];M[G]=[M[G][B]-H*M[A][B]for B in C(B)]
	return D
def AN(M):
	D=I(M);A=[[F(M[A][B])for B in C(D)]+[F(J(A==B))for B in C(D)]for A in C(D)]
	for B in C(D):
		G=o(C for C in C(B,D)if A[C][B]!=0);A[B],A[G]=A[G],A[B];H=A[B][B];A[B]=[A/H for A in A[B]]
		for E in C(D):
			if E!=B and A[E][B]:K=A[E][B];A[E]=[A[E][C]-K*A[B][C]for C in C(2*D)]
	return[A[D:]for A in A]
mm=lambda A,B:[[H(A[D][C]*B[C][E]for C in C(I(B)))for E in C(I(B[0]))]for D in C(I(A))];L=lambda A:[list(A)for A in T(*A)]
def x(M):A=I(M);return N(F(H(B[D]*M[D][E]*B[E]for D in C(A)for E in C(A)),4)for B in product((1,-1),repeat=A))
b={6:D(X**3/6),5:D(8*X**2/15),4:D(X**2/2),3:D(4*X/3),2:D(X)}
class c:
	def __init__(A,M):A.n=I(M);A.h=sqrt_up(x(M));A.isd=D(1/sqrt_dn(det(M)))
	def vol(A,R2,pad=True):B=sqrt_up(R2)+(A.h if pad else 0);return D(b[A.n]*B**A.n*A.isd)
assert mm(L(S),mm(G,S))==G,'G not S-invariant';AO=mm(S,S);assert mm(S,AO)==[[J(A==B)for B in C(6)]for A in C(6)]
for Q in([1,2,3,4,5,6],[0,0,0,7,-2,5]):d=Q[3],-Q[4],Q[5];f=[H(S[B][A]*Q[A]for A in C(6))for B in C(6)];assert(f[3],-f[4],f[5])==(d[1],d[2],d[0])
assert DELTA>=EPS_OR_MAX;j=W_A*G_SC*R_A_MAX**2;assert(1+EPS_OR_MAX)*W_A*G_SC*F(36400,100)**2<=(1+DELTA)*j;R=j/W_A;B2=j/s;E6=c(G)
def e(i):return[J(i==A)for A in C(6)]
def add(*A):return[H(A)for A in T(*A)]
def neg(v):return[-A for A in v]
A9={'s_x=0':([0,0,0,1,-1,1],[e(0),e(1),e(2),add(e(3),e(4)),add(e(4),e(5))]),'x0=x1':([0,0,0,1,1,0],[e(0),e(1),e(2),add(e(3),neg(e(4))),e(5)]),'x1=x2':([0,0,0,0,1,1],[e(0),e(1),e(2),e(3),add(e(4),neg(e(5)))]),'x2=x0':([0,0,0,1,0,-1],[e(0),e(1),e(2),add(e(3),e(5)),e(4)])};n=[]
for(AP,(A1,g))in A9.items():assert U(H(A*B for(A,B)in T(A1,A))==0 for A in g);AQ=o(e(A)for A in C(6)if abs(H(A*B for(A,B)in T(A1,e(A))))==1);assert abs(det(L(g+[AQ])))==1;p=L(g);n.append(c(mm(L(p),mm(G,p))))
AR=c([A[:3]for A in G[:3]]);AS=c([A[1:]for A in G[1:]])
def AA(s):A=s*R;return D((E6.vol(A)+H(B.vol(A)for B in n)+AR.vol(A))/6)
def cnt_b_up(s):A=s*B2;return D((E6.vol(A)+AS.vol(A)+2)/2)
def AB(u):return J(cnt_b_up(min(u,QB_MAX)+DELTA))+1+SEC_PAD
k=[[F(G[A][B])-F(G[A][0]*G[0][B],G[0][0])for B in C(1,6)]for A in C(1,6)];Aa=D(1/sqrt_dn(det(k)));AT=c(k);AC=[]
for(AP,(A1,g))in A9.items():AD=[A[1:]for A in g if A[0]==0];assert I(AD)==4;AF=L(AD);AC.append(c(mm(L(AF),mm(k,AF))))
AU=c([A[:2]for A in k[:2]])
def A2(s):A=s*R;B=D((AT.vol(A)+H(B.vol(A)for B in AC)+AU.vol(A))/6);return D(AA(s)/A3+B)
def SB(s):return A2(s)
Ha_EXACT=J(AA(QA_MAX+DELTA))+1;N_SC=1+Ha_EXACT
def main():X=AB(O[0]);I=AB(O[1]);Q,L=K_STRIDES;assert X<=1<<Q and I<=1<<L;AQ=1<<Q;AR=1<<L;S=A2(QA_MAX);x=min(QA_MAX,F(1)-O[0]+DELTA);A1=A2(x);n=D(F(N_SC)*F(I));T=J(cnt_b_up(QB_MAX+DELTA))+1;o=Ha_EXACT;assert o<=J(A3*S);b=AN(G);A9=[sqrt_up((QA_MAX+DELTA)*R*b[A][A])for A in C(6)];AA=[sqrt_up((QB_MAX+DELTA)*B2*b[A][A])for A in C(6)];AC=[sqrt_up((F(1)+DELTA)*R*b[A][A])for A in C(6)];AD=[sqrt_up((F(1)+DELTA)*B2*b[A][A])for A in C(6)];p=U(AC[A]<F(A6[A]+1)for A in C(6))and U(AD[A]<F(l[A]+1)for A in C(6))and 8*W<1<<64 and Z<1<<59;r=I<=a and X<=1<<Q and I<=1<<L and T<a and V+I<1<<52;AE=q;AF=1;s=8*(1<<B);t=STAGEB_G_SP*8+(B+1)*s*8+H((1<<B-A)*(8*(1<<A)+B+4)for A in C(B+1))*8+8*N(STAGEB_G_SP,s)*8+24*(1<<B);u=7*(1<<E);AG=F_NODE_SP*8+(E+1)*u*8+H((1<<E-A)*(7*(1<<A)+E+4)for A in C(E+1))*8+8*N(F_NODE_SP,u)*8+24*(1<<E)+N_B*P;e=4*(1<<E_S2);AI=(F_NODE_SP_S2+e)*8+(E_S2+1)*e*8+H((1<<E_S2-A)*(4*(1<<A)+E_S2+4)for A in C(E_S2+1))*8+8*N(F_NODE_SP_S2,e)*8+24*(1<<E_S2)+N_B*P;f=N(AG,AI);g=16*T+y+(1<<30);c=D(F(I)+17*q+(1<<20));h=-(-c.numerator//c.denominator>>AJ)+1;i=8*W+8*m+17*N_SC*A4+A5+8*N_SC+32*T+(1<<14)+AK+AL+A8+(1<<61);AO=F(2)**57 if A0<=57 else AH;d=z+AO+1072*S;v=D(n+N_SC*(17*q+(1<<20))+Y*d+N_B*g+i+f+F(2)**64+F(2)**64+F(2)**60);A=lambda x:K(log2(F(x).numerator)-log2(F(x).denominator))+5e-07;AP=[(Q,M(K(O[0]+DELTA),7),M(A(S),4)),(L,M(K(O[1]+DELTA),7),M(A(A1),4))];k=dict(T12_MAX_log2=A(j),corner_h_a=K(E6.h/sqrt_dn(R)),corner_h_b=K(E6.h/sqrt_dn(B2)),CB0_log2=A(X),CB1_log2=A(I),kappa_max=L,Ea_plus_log2=A(o),Eb_plus_log2=A(T),SA1_log2=A(S),SB1_log2=A(S),n_sc_nodes=N_SC,n_list_nodes=Y,n_bcoord_nodes=N_B,max_rows_per_Cs=AF,epoch_buf_bytes=AE,skew_stride_bytes=A4,row_vbase=V,stageb_g_L=B,stageb_g_bytes=t,stageb_cap_bytes=y,bcoord_node_log2=A(g),f_node_L=E,f_node_log2=A(f),levels=AP,score_rows_total_log2=A(n),score_node_log2=A(c),score_node_blocks_log2=A(h),emitter_log2=A(i),list_node_log2=A(d),list_pool_cap_log2=A(z),machine_total_log2=A(v),box_ok=p,sink_ok=r,amax=[M(K(A),2)for A in A9],bmax=[M(K(A),2)for A in AA]);w=dict(delta_ge_eps_or=DELTA>=EPS_OR_MAX,box_ok=p,sink_ok=r,shell0_fits_2_49=X<=1<<Q,shell1_fits_2_52=I<=1<<L,stageb_g_fits_ok=t<=y,bcoord_node_lt_2_64=g<1<<64,f_node_lt_2_64=f<1<<64,score_node_lt_2_64=c<F(2)**64,row_block_fits_26_bits=h<1<<26,row_block_fits_29_bits=h<1<<29,max_rec_addr_lt_2_52=V+I<1<<52,max_rec_addr_lt_2_64=V+I<1<<64,a_tab_8b_and_1plane_btab_ok=8*W+8*m<1<<64,dummy_arena_ok=42*T*8<A5,pt_e3_bounds_ok=A7>8384512 and AM<A8,emitter_lt_2_64=i<2**64,list_node_lt_2_64=d<2**64,b1_disjoint_va_ok=(1<<52)+d<2**64,machine_lt_2_100=v<F(2)**100);k['checks']=w;k['ok']=U(w.values());return k
if __name__=='__main__':import json,time as AG;AV=AG.time();i=main();i['seconds']=M(AG.time()-AV,3);print(json.dumps(i,indent=1,default=str));sys.exit(0 if i['ok']else 1)
def ko(p):
	H=',';import io;D={};B=_A;E=[]
	for A in open(p,encoding='ascii').read().split('\n'):
		if A.startswith('.macro K_'):F=A.split(_A,2);B=F[1];D[B]=[A.strip()for A in F[2].split(H)]if len(F)>2 else[],[];continue
		if B is not _A:
			if A=='.endm':B=_A
			else:D[B][1].append(A)
			continue
		C=A.split(_A,1)
		if C and C[0]in D:
			I,J=D[C[0]];K=[A.strip()for A in C[1].split(H)]if len(C)>1 else[]
			for G in J:
				for(L,M)in zip(I,K):G=G.replace('\\'+L,M)
				E.append(G)
		else:E.append(A)
	return io.StringIO('\n'.join(A if A==''or A[:2]=='//'or A[-1]==':'or A[0]==' 'else' '+A.replace(H,', ')for A in E))