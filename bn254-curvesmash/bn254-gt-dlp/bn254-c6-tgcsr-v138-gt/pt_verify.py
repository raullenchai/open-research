_E='null_ev';_D='//@end';_C='ev_c';_B='K';_A='p';DQ=enumerate;CG=divmod;CH=bytearray;CI='in_place_atab_flush';CJ='t2_long';CK='//@ntt55_start';CL='.Lp_top2';Ar='bl';As=None;CM='chain_table_E9';D2='chain_table_E8';D1='global';CN='orbits_with_runs';CO='flush_E9';CP='ok_runs';CQ='exact_ball_selfcheck_bad';CR='orbits';CS='seconds';CT='mnemonics_executed';CU='nmaxpos';CV='geometry_matches_file';CX='pkg_counter_agrees';CY='l3_counted';CZ='/kernels_v32.s';Ca=' b .Lp_top2\n .else\n ROWDISP_EVEN\n .endif\n .endm\n .macro LBLT';Cb='tails_are_the_segments';Cc='^\\s+[a-z][a-z0-9.]*\\b';Cd='region';Ce='pt_tb_regions';Cf='pt_orbit_check';Cg='CHK_K1';At='e3_build_bin';Ch='slow_pairs';Ci='dev_ex';Cj='pt_empty_init';Ck='first_bad';Cl='handoff3c';Cm='handoff3b';Cn='handoff3a';Co='null_nl';Cp=CL;Dv='FR_3DA0';Cq='FR_DA2';CW='FR_DA1';Cr='famof_tab';Cs='OFFKEY';Ct='CHAFAM';Cu='.ifndef';Cv='staddb';Cw=ValueError;BS='pop';BT='t2_chunked';BU='prices';BV='cert';BW='caught';BX='t3w';BY='t2f';BZ='removed_old_handoff_lines';C3='.Lmb_t';C2='cases';C1='G_SCR';Ba='O_K1';Bb='rows_skip';Cx='rows_emitting';Bc='dyn';Bd='hand';Be='l3_exit';Bv='node';Bf='last';Bg='FR_U3';Bh='cha_null';Bi='NULLSLOT';Bj='KKEY';Bk='.ifdef';Bl='.rept';Bm='.macro';Bn='neg';Bo='csneg';Bp='ands';Bq='cmp';Br='blr';Bs='tbz';Bt='cbz';Bu='wzr';Bw='xzr';DR='little';Bx='empty_nodes';By='unweighted_size_biased_sample';Bz='CW3';Au='fallback';B_='/kernels_pt.s';Av='t6';Aw='flushes';C0='leaves';Ax='fault';Ay='PBITS';Az='OFF';A_='REGBYTES';B1=_D;B3='//@seg';B4='\n';BA='ldp';B5='csinc';B6='tbnz';B7='uxtw';B8='cands_P';B9='rows_P';BB='rows_exec';BC='BMS';B2='c4';BD='GW';B0='EK';BE='C2';BF=next;A=Exception;BG=list;AZ='t3p';Am='count_dev';Aa='row_disp';Ab='node_L2';Ac='.if';Ad='//';Ae='sxtw';Af='asr';Ag='lsr';Ah='lam';Ai='CW';AJ='PRICE_ROW';AK='PRICE_CAND';AL='row';AM='null_last';AN='NF3';AO='SPANK';AP='LASTADD';AQ='lsl';AR=tuple;A7='t3';AS='.Ltop_3';A8='PRICE_HAND';AE='EBITS';A9='over';AA='miss';C4='c3';A3='GX';A4='t1';AB='pt_l3_next';A0='NF';z='NMAXPOS';A5=False;x='rows';w=abs;v='nodes';o='maxover_ppm';u='x';s='cands';q='T';r='AE';t='DB';p='DA';n='gate';i='per_orbit';h=DQ;f='E8';e='bad';d='ret';c='MU';b=CG;a=sorted;Y='#';X=set;j='E';T=str;S=min;I=bool;P=max;N=all;L='t2';J=round;H=sum;K=int;G=As;E=dict;D='ok';C=len;B=range;import random,re as W,struct as C5,time,stor_bound as Aj;Cy,Cz,C_=C5.Struct('<Q'),C5.Struct('<I'),C5.Struct('<H');DT,DU,DV,DW,DX,DY,DZ=W.compile('(\\S+)\\s*-\\s*(\\S+)'),W.compile('\\.[A-Za-z_]\\w*:'),W.compile('([A-Za-z_.$][\\w.$]*|\\d+):\\s*(.*)$'),W.compile('\\s*,\\s*'),W.compile('\\s+'),W.compile('-?(0x[0-9a-fA-F]+|\\d+)'),W.compile('#([^,\\]!\\s][^,\\]!]*)');Da=W.compile('#([^,\\]!]*)');from fractions import Fraction as Fr;from math import isqrt,log2;import v20_lat_b2 as Q,stor_bound as SB;M=(1<<64)-1;y=(1<<32)-1;D0=1<<32;k=E(CW=26,PB=28,CW3=24,EB=26);k_B=E(CW=26,PB=30,CW3=24,EB=28);PT_SPLIT=1<<60;PT_GATE_B=250;D3=40*(1<<64)//10**6+1;PT_GATES=100,125,150;PT_G=2
def pt_cert(d,lam,T,gate=G,geo=G,isq=isqrt):
	Q=isq;L=gate;M=geo or k;Y,o,R,p=M[Ai],M['PB'],M[Bz],M['EB'];L=L if L is not G else PT_GATES[PT_G]*(1<<64)//10000;Z=lambda n:Q(n-1)+1;I=lambda a,b:-(-a//b);a=(1<<64)-1;U=1<<32;C=12;V=[S(a,(d[A+1]<<64)//(d[A]*T))for A in B(C)];q=[((d[A]*T<<38)+d[A+1]-1)//d[A+1]for A in B(C)];W=[0]*C
	for A in B(C-1,-1,-1):W[A]=Q((d[A]*T+d[A+1]-1)//d[A+1])+1+H((A+1)//2 for A in W[A+1:])
	J=[H(W[A+1:])+1 for A in B(C)];b=lambda k,D:(P(D-J[k],0)>>13)**2*V[k]>>64;X=E(C1=N(2*w(lam[A][C])<=d[C+1]for A in B(C)for C in B(A)),C2=N(1<<39<=V[A]<a and 0<d[A+1]<d[A]*T for A in B(3)),C3=b(1,120*U+1)>1<<38 and b(2,120*U+1)>1<<38);K=[0]*C;c=0
	for A in B(C-1,0,-1):K[A]=I(J[A]+Q((q[A]>>26)+1<<52)+1+(1<<25),U)+c;c+=K[A]+1>>1
	e=H(K[3:]);f=e+K[2];r=f+K[1];g=(1<<Y)-1+f;h=(1<<Y)-1+J[0]+r;D=[A+1 for A in V[:3]];F=[Z(A)for A in D];i=I(D[1]*g*g+D[0]*h*h,1<<64);j=Z(i);O=8192+J[1];l=(1<<27)+2*O*F[1]+(2*O*F[1]>>30)+I(D[1]*O*O,1<<64)+4+(D[0]>>12)+(D[0]>>37)+2*F[0]+(2*F[0]>>12)+5;s=l+i+(j<<33)+I(j*l,1<<32)+1;t=((1<<p)+(1<<o)<<26)+(F[2]<<R+1)+(F[2]>>38-R)+(D[2]>>64-2*R)+(1<<26)+3;u=I(2*(8192+J[2]+e)*F[2]*1003,1000)+(1<<27)+2;m=D3+u+t+s;X[n]=m<=L;return N(X.values()),(m,1<<64),X
CERT=[]
def D4(orbs,gates=PT_GATES):
	A=gates;O=Q.M.OP['p_lat'];B=[];R={};D=E(C1=0,C2=0,C3=0);I={A:0 for A in A};L=0;del CERT[:]
	for(T,i,Z,b,c)in orbs:
		F=T>=PT_SPLIT;d=k_B if F else k;e=PT_GATE_B if F else A[PT_G];U,(M,j),G=pt_cert(Z,b,c,gate=e*(1<<64)//10000,geo=d);B.append(M);CERT.append((U,M))
		for V in D:D[V]+=not G[V]
		f=K((log2(T)-O)//1.5);W=R.setdefault(f,[0]*(1+C(A)));W[0]+=1
		if F:L+=not U
		for(g,X)in h(A):Y=not(G['C1']and G[BE]and G['C3'])or M>(PT_GATE_B if F else X)*(1<<64)//10000;I[X]+=Y;W[1+g]+=Y
	N=lambda e:J(e*100/(1<<64),5);return E(n=C(B),eps_min_pct=N(S(B)),eps_mean_pct=N(H(B)//C(B)),eps_max_pct=N(P(B)),fallbacks_at_gate_pct={A/100:I[A]for A in A},fallbacks_tierB=L,gate_pct=A[PT_G]/100,gate_b_pct=PT_GATE_B/100,failed_checks=D,bands_1p5bit=[(O+1.5*B,A[0],A[1:])for(B,A)in a(R.items())],ok=D['C1']+D[BE]+D['C3']==0 and I[A[PT_G]]==0 and L==0)
def pt_orb(o,full=1):
	O,G,C,N,I=o;D=12;A=E(p=O,B=G,d=C,lam=N,T=I);A[c]=[[(N[E][A]<<32)//C[A+1]if E>A else 0 for A in B(D)]for E in B(D)];A[B0]=[S(M,(C[A+1]<<64)//(C[A]*I))for A in B(D)];A[BD]=[((C[A]*I<<38)+C[A+1]-1)//C[A+1]for A in B(D)];J=[0]*D
	for F in B(D-1,-1,-1):J[F]=isqrt((C[F]*I+C[F+1]-1)//C[F+1])+1+H((A+1)//2 for A in J[F+1:])
	A[A3]=[H(J[A+1:])+1 for A in B(D)];A[C4]={};A[B2]={};A['c5']={}
	if not full:return A
	A[p]=[8*Q._mr_da(G[A][:6])&M for A in B(D)];A[t]=[8*H(G[C][6+A]*Q.WB_MR[A]for A in B(6))&M for C in B(D)];A['A0']=A2+8*Q.A_OFF_MR&M;A['B0']=U+8*Q.B_OFF_MR&M;A[r]=[Q._st_f3(G[A])for A in B(D)];K=Q._add_st_f3;L=A[r][0];P=K(L,L);A[BC]=[(1 if Q._bad_st_f3(A)else 0)|(2 if Q._bad_st_f3(K(A,L))else 0)|(4 if Q._bad_st_f3(K(A,P))else 0)for A in B(729)];return A
def D5(O,k,D):return(P(D-O[A3][k],0)>>13)**2*O[B0][k]>>64
def D6(M):return isqrt(M<<52)+1
def pt_geo(O,f1,bp,mut=0):
	C=mut;G='g',f1,bp,C;H=O[C4]
	if G in H:return H[G]
	M=k_B if O[_A]>=PT_SPLIT else k;I,J=M[Ai],M['PB'];U=1<<38-J;V=((bp+1<<J)-1 if C!=2 else bp<<J)if bp<U-1 else 1<<38;D=f1<<I;N=D if C==1 else(f1+1<<I)-1;P=O[A3][0];W=O[A3][1];X=O[B0][1];Y=O[BD][0];Z=O[c][1][0];a=0 if C==1 else 1<<I;A=[]
	for E in(-1,1):
		K=[]
		for L in B(0 if E<0 else 1,-121 if E<0 else 121,E):
			F=L<<32;b=0 if D<=F<=N else D-F if F<D else F-N;Q=b-W;R=V-((Q>>13)**2*X>>64 if Q>0 else 0)
			if R<0:break
			S=isqrt((R*Y>>64)+1<<52)+1;T=-Z*L;K.append((L,T-P-S+D0-1,T+P+S-1+a))
		A=K[::-1]+A if E<0 else A+K
	H[G]=A;return A
def pt_rows(O,f1,f0,bp,mut=0):
	B=f1,f0,bp,mut;C=O[C4]
	if B in C:return C[B]
	E=k_B if O[_A]>=PT_SPLIT else k;A=f0<<E[Ai];D=[(D,B+A>>32,C+A>>32)for(D,B,C)in pt_geo(O,f1,bp,mut)if B+A>>32<=C+A>>32];C[B]=D;return D
def pt_e3(O,cell,b3,mut=0):
	E=cell;F=E,b3,mut
	if F in O[B2]:return O[B2][F]
	H=k_B if O[_A]>=PT_SPLIT else k;K,L,M=H[Bz],H['EB'],H['PB'];X=1<<38-M;Q=E<<K;R=(E+1<<K)-1;T=(b3+1<<L)-1 if b3<1<<38-L else 1<<38;A=[]
	for D in(-1,1):
		I=[]
		for U in B(0 if D<0 else 1,-121 if D<0 else 121,D):
			J=U<<32;Y=0 if Q<=J<=R else S(w(Q-J),w(R-J));V=D5(O,2,Y)
			if V>T:break
			I.append((U,P(S(T-V>>M,X-1)-(mut==3),0)))
		A=I[::-1]+A if D<0 else A+I
	assert N(A[B][0]+1==A[B+1][0]for B in B(C(A)-1));W=(A[0][0],[A for(B,A)in A])if A else G;O[B2][F]=W;return W
def pt_node_data(O,x,rem3):C=O[c];A=lambda k:-H(C[A][k]*x[A]for A in B(k+1,12));return E(x=BG(x),C2=A(2),c1b=A(1),c0b=A(0),rem3=rem3)
def pt_cands(O,nd,mut=0):
	B=mut;C=k_B if O[_A]>=PT_SPLIT else k;A,I,R=C[Ai],C[Bz],C['EB'];D=O[c];J=nd[BE];S=J>>32;E=pt_e3(O,J>>I&(1<<32-I)-1,nd['rem3']>>R,B==3 and 3);F=[];T=B if B<3 else 0
	if E is G:return F
	for(U,K)in h(E[1]):H=S+E[0]+U;L=nd['c1b']-D[2][1]*H;V=nd['c0b']-D[2][0]*H;M=L>>32;N=V-D[1][0]*M;P=L>>A&(1<<32-A)-1;Q=N>>A&(1<<32-A)-1;F.append((H,(P,Q,K),N>>32,M,pt_rows(O,P,Q,K,T)))
	return F
def Db(O,nd,mut=0):
	A=X()
	for(C,K,D,E,F)in pt_cands(O,nd,mut):
		for(G,H,I)in F:
			for J in B(H,I+1):A.add((C,E+G,D+J))
	return A
def pt_ball(O,x,e=0):
	D,A,V=O['d'],O[Ah],O[q];E,F,C=D[1],D[2],D[3];W=H(Fr((D[C+1]*x[C]+H(A[B][C]*x[B]for B in B(C+1,12)))**2,D[C]*D[C+1])for C in B(3,12));Y=E*F*C;G=(Fr(V)*(1+Fr(e,1<<64))-W)*Y//1;J=X()
	if G<0:return J
	G=K(G);L=H(A[B][2]*x[B]for B in B(3,12));Q=isqrt(G//E)
	for I in B(-((L+Q)//C),(Q-L)//C+1):
		M=G-(C*I+L)**2*E
		if M<0:continue
		N=A[2][1]*I+H(A[B][1]*x[B]for B in B(3,12));R=isqrt(M//C)
		for P in B(-((N+R)//F),(R-N)//F+1):
			S=M-(F*P+N)**2*C
			if S<0:continue
			T=A[1][0]*P+A[2][0]*I+H(A[B][0]*x[B]for B in B(3,12));U=isqrt(S//(F*C))
			for Z in B(-((T+U)//E),(U-T)//E+1):J.add((I,P,Z))
	return J
def D7(O,x,t):
	C,F=O['d'],O[Ah];D=[t[2],t[1],t[0]]+BG(x[3:]);E=0
	for A in B(12):E+=Fr((C[A+1]*D[A]+H(F[B][A]*D[B]for B in B(A+1,12)))**2,C[A]*C[A+1])
	return E/O[q]
def pt_ch(O,x,k,rem):
	D=rem;A,R,G=O['d'],O[Ah],O[q];S,T,I=O[c],O[BD],O[A3];E=[]
	if A[k+1]>=G*A[k]:
		J=H(R[A][k]*x[A]for A in B(k+1,12));K=-J//A[k+1];L=G*A[k]*A[k+1];M=D*L
		for C in B(K-1,K+3):
			N=(1<<38)*(A[k+1]*C+J)**2
			if N<=M:E.append((C,-((N-M)//L)))
	else:
		F=-H(S[A][k]*x[A]for A in B(k+1,12));P=D6((D*T[k]>>64)+1)
		for C in B(F-I[k]-P+D0-1>>32,(F+I[k]+P>>32)+1):
			Q=D5(O,k,w((C<<32)-F))
			if Q<=D:E.append((C,D-Q))
	return E
def D8(O,n,seed,tries=300):
	J=random.Random(seed);D=[];G=X()
	for L in B(tries):
		A=[0]*12;E=1<<38;H=1
		for I in B(11,2,-1):
			F=pt_ch(O,A,I,E)
			if not F:H=0;break
			K,E=J.choices(F,[A+1 for(B,A)in F])[0];A[I]=K
		if H and AR(A)not in G:
			G.add(AR(A));D.append(pt_node_data(O,A,E))
			if C(D)>=n:break
	return D
def C6(r):A=r[BB]/P(r[B9],1);B=r[s]/P(r[B8],1);C=(r['N']-r[j])/P(r[j],1);r[By]=E(rows=J(A,5),cands=J(B,5),extra=J(C,5),note='not production means (weighted by budget+1); production factors derived in pt_pop');return r
def BH(O,nodes,e,mut=0,kv=G):
	J=nodes;A=E(nodes=C(J),E=0,N=0,miss=0,over=0,rows=0,cands=0,maxover_ppm=0,empty_nodes=0,cands_P=0,rows_P=0,rows_exec=0)
	for B in J:
		F=pt_ball(O,B[u]);G=Db(O,B,mut);L=pt_ball(O,B[u],e);I=pt_cands(O,B,mut);A[s]+=C(I);A[x]+=H(C(A[4])for A in I);A[BB]+=H(P(1,C(pt_pieces(A[4],kv)))for A in I);A[B8]+=C({A[0]for A in F});A[B9]+=C({A[:2]for A in F});A[j]+=C(F);A['N']+=C(G);A[AA]+=C(F-G);A[A9]+=C(G-L);A[Bx]+=not G
		for M in G-F:A[o]=P(A[o],K((D7(O,B[u],M)-1)*10**6))
	A[D]=A[AA]==0 and A[A9]==0 and A[j]>0;return C6(A)
def Dc(O,nd):
	A=pt_ball(O,nd[u]);J=nd[u];C=0
	if not A:return 0
	D=[A[0]for A in A];E=[A[1]for A in A];F=[A[2]for A in A]
	for G in B(S(D)-1,P(D)+2):
		for H in B(S(E)-1,P(E)+2):
			for I in B(S(F)-1,P(F)+2):C+=((G,H,I)in A)!=(D7(O,J,(G,H,I))<=1)
	return C
R=[0]*40;F=[0,0,0,0];CODEB=0x600000000000;STOPA=0x5ffffffffff0;AC=31232<<32
class Fault(A):0
class Ak(A):0
def BI(v):v&=M;return v-(1<<64)if v>>63 else v
def l(v):v&=y;return v-(1<<32)if v>>31 else v
class Dd:
	def __init__(A):A.reg=[];A.pg={}
	def add(A,lo,hi,fn=G):A.reg.append((lo,hi,fn))
	def chk(B,a,n,w):
		for(C,D,A)in B.reg:
			if C<=a and a+n<=D:
				if w and A:raise Fault('write to table %x'%a)
				return A
		raise Fault(('write %x'if w else'read %x')%a)
	def rd(C,a,n):
		A=a&4095;B=C.pg.get(a>>12)
		if B is not G and A+n<=4096:return Cy.unpack_from(B,A)[0]if n==8 else Cz.unpack_from(B,A)[0]if n==4 else C_.unpack_from(B,A)[0]if n==2 else B[A]
		D=C.chk(a,n,0)
		if D:return D(a)
		if B is G and A+n<=4096:return 0
		return C.rd(a,4096-A)|C.rd(a+4096-A,n-4096+A)<<8*(4096-A)
	def wr(D,a,n,v):
		A=a&4095;B=D.pg.get(a>>12);v&=(1<<8*n)-1
		if B is not G and A+n<=4096:
			if n==8:Cy.pack_into(B,A,v)
			elif n==4:Cz.pack_into(B,A,v)
			elif n==2:C_.pack_into(B,A,v)
			else:B[A]=v
			return
		D.chk(a,n,1)
		while n:A=a&4095;C=S(n,4096-A);B=D.pg.setdefault(a>>12,CH(4096));B[A:A+C]=(v&(1<<8*C)-1).to_bytes(C,DR);v>>=8*C;a+=C;n-=C
MEM=Dd();EM=[];Dw={};De={'||':lambda a,b:K(I(a or b)),'&&':lambda a,b:K(I(a and b)),'|':lambda a,b:a|b,'^':lambda a,b:a^b,'&':lambda a,b:a&b,'==':lambda a,b:K(a==b),'!=':lambda a,b:K(a!=b),'<':lambda a,b:K(a<b),'>':lambda a,b:K(a>b),'<=':lambda a,b:K(a<=b),'>=':lambda a,b:K(a>=b),'<<':lambda a,b:a<<b,'>>':lambda a,b:a>>b,'+':lambda a,b:a+b,'-':lambda a,b:a-b,'*':lambda a,b:a*b,'/':lambda a,b:a//b,'%':lambda a,b:a%b};C7={'||':1,'&&':1,'==':2,'!=':2,'<':2,'>':2,'<=':2,'>=':2,'+':3,'-':3,'|':4,'&':4,'^':4,'*':5,'/':5,'%':5,'<<':5,'>>':5};D9={}
def A6(e,sym):
	B=D9.get(e)
	if B is G:
		D=W.findall('0x[0-9a-fA-F]+|\\d+|[A-Za-z_.$][\\w.$]*|<<|>>|<=|>=|==|!=|&&|\\|\\||[-+*/%&|^~!<>()]',e);A=[0]
		def F():
			B=D[A[0]];A[0]+=1
			if B=='(':C=E(0);A[0]+=1;return C
			if B in'-~!':C=F();return(lambda S:-C(S))if B=='-'else(lambda S:~C(S))if B=='~'else lambda S:K(not C(S))
			if B[0].isdigit():G=K(B,0);return lambda S:G
			return lambda S:S[B]
		def E(m):
			B=F()
			while A[0]<C(D)and D[A[0]]in C7 and C7[D[A[0]]]>m:G=D[A[0]];A[0]+=1;H=E(C7[G]);B=(lambda a,b,g:lambda S:g(a(S),b(S)))(B,H,De[G])
			return B
		B=D9[e]=E(0)
	return B(sym)
def split(r):
	if'['not in r:return[A.strip()for A in r.split(',')]if r.strip()else[]
	C=[];A='';D=0
	for B in r:
		D+=(B=='[')-(B==']')
		if B==','and D==0:C.append(A.strip());A=''
		else:A+=B
	if A.strip():C.append(A.strip())
	return C
def O(t,d=0):
	if t in(Bw,Bu):return 33 if d else 31
	return 32 if t in('sp','wsp')else K(t[1:])
AT={'eq':lambda:F[1],'ne':lambda:not F[1],'cs':lambda:F[2],'hs':lambda:F[2],'cc':lambda:not F[2],'lo':lambda:not F[2],'mi':lambda:F[0],'pl':lambda:not F[0],'vs':lambda:F[3],'vc':lambda:not F[3],'hi':lambda:F[2]and not F[1],'ls':lambda:not F[2]or F[1],'ge':lambda:F[0]==F[3],'lt':lambda:F[0]!=F[3],'gt':lambda:not F[1]and F[0]==F[3],'le':lambda:F[1]or F[0]!=F[3],'al':lambda:1};C8={'eq':'ne','ne':'eq','cs':'cc','cc':'cs','hs':'lo','lo':'hs','mi':'pl','pl':'mi','hi':'ls','ls':'hi','ge':'lt','lt':'ge','gt':'le','le':'gt'};DC='ldr x28, [x5]','ldr x28, [x5, x27]','ldr x28, [x5, x11]','ldr x28, [x5, x13]','ldr x28, [x5, x15]','ldr x28, [x5, x17]','ldr x28, [x5, x16]','ldr x28, [x5, x4]','ldr x28, [x5, x27, lsl #3]';V={};BJ=[0]
def BK(o,i,m):
	E=o[i]
	if E[0]==Y:
		F=K(E[1:],0)
		if i+1<C(o):F<<=K(o[i+1].split(Y)[1])
		F&=m;return lambda:F
	B=O(E)
	if i+1<C(o):
		D,A=(o[i+1].split()+['#0'])[:2];A=K(A[1:])
		if D==AQ:return lambda:R[B]<<A&m
		if D==Ag:return lambda:(R[B]&m)>>A
		if D==Af:G=l if m==y else BI;return lambda:G(R[B])>>A&m
		if D==Ae:return lambda:l(R[B])<<A&m
		if D==B7:return lambda:(R[B]&y)<<A&m
	return lambda:R[B]&m
def Al(o,k):
	D=o[k];A=O(D[1:].split(',')[0].split(']')[0].strip());B=[A.strip()for A in D[1:D.index(']')].split(',')]
	if C(o)>k+1:
		E=K(o[k+1][1:],0)
		def F():B=R[A];R[A]=B+E&M;return B
		return F
	if C(B)==1:return lambda:R[A]
	if B[1][0]==Y:
		E=K(B[1][1:],0)
		if D.endswith('!'):
			def F():B=R[A]+E&M;R[A]=B;return B
			return F
		return lambda:R[A]+E&M
	G=O(B[1]);H=K(B[2].split(Y)[1])if C(B)>2 and Y in B[2]else 0;I=B[2].split()[0]if C(B)>2 else AQ
	if I==Ae:return lambda:R[A]+(l(R[G])<<H)&M
	if I==B7:return lambda:R[A]+((R[G]&y)<<H)&M
	return lambda:R[A]+(R[G]<<H)&M
def Df(t,pc,A):
	n='ls64 align %x';h='ld64b';o='emit address a';p='orr';q='and';r='cmn';s='subs';v='adds';x='sub';Z=pc;D,AC,A5=t.partition(' ');B=split(A5)
	if A.sink and t=='ldadd x1, x0, [x2]':
		def J():
			B=R[2]&M;C=B-A2
			if C<0 or C&7 or C>>3>=Q.PROD_MA_MR:raise Fault(o)
			DG[0]=B
			if BJ[0]:A=V.get(B,MEM.rd(PTB,8));V[B]=A+R[1]&M;R[0]=A
			else:A=MEM.rd(PTB,8);MEM.wr(PTB,8,A+R[1]&M);R[0]=A
		return J
	if A.sink and t=='str x0, [x2]':
		def J():
			B=R[2]&M;A=B-A2
			if A<0 or A&7 or A>>3>=Q.PROD_MA_MR:raise Fault(o)
			if BJ[0]:V[B]=R[0]&M
			else:MEM.wr(PTB,8,R[0]&M)
		return J
	if t in DC and A.sink:
		z=DC.index(t);A6=(As,27,11,13,15,17,16,4,27)[z];A7=3 if z==8 else 0
		def J(_rm=A6,_sh=A7):
			A=R[5]+(R[_rm]<<_sh if _rm is not As else 0)&M;B=A-U
			if B<0 or B&7 or B>>3>=Q.PROD_MB_MR:raise Fault('emit address b')
			EM.append((DG[0],A));R[28]=A
		return J
	if D in('b',Ar):
		def J():
			if D==Ar:R[30]=CODEB+4*(Z+1)
			return A.pcof(B[0],Z)
		return J
	if D[:2]=='b.':
		W=AT[D[2:]]
		def J():
			if W():return A.pcof(B[0],Z)
		return J
	if D in(Bt,'cbnz'):
		I=O(B[0]);E=y if B[0][0]=='w'else M;i=D==Bt
		def J():
			if(R[I]&E==0)==i:return A.pcof(B[1],Z)
		return J
	if D in(Bs,B6):
		I=O(B[0]);S=K(B[1][1:],0);i=D==Bs
		def J():
			if(not R[I]>>S&1)==i:return A.pcof(B[2],Z)
		return J
	if D in('br',Br,d):
		I=O(B[0])if B else 30
		def J():
			B=R[I]
			if D==Br:R[30]=CODEB+4*(Z+1)
			return A.ja(B)
		return J
	if D=='adr':
		H=O(B[0],1)
		def J():C=A.dadr(B[1]);R[H]=CODEB+4*A.pcof(B[1],Z)if C is G else C
		return J
	if D=='nop':return lambda:G
	a=B[0][0]=='w'if B else 0;E=y if a else M;N=l if a else BI;S=32 if a else 64
	if D in('add',x,v,s,Bq,r):
		if D in(Bq,r):B=[Bu if a else Bw]+B;D=s if D==Bq else v
		H=O(B[0],1);I=O(B[1]);P=BK(B,2,E);A0=D[:3]==x
		if D[-1]!='s':
			if A0:
				def J():R[H]=R[I]-P()&E
			else:
				def J():R[H]=R[I]+P()&E
			return J
		def J():
			A=R[I]&E;B=P()
			if A0:C=A-B&E;F[2]=K(A>=B);F[3]=K(N(A)-N(B)!=N(C))
			else:C=A+B&E;F[2]=K(A+B>E);F[3]=K(N(A)+N(B)!=N(C))
			F[0]=C>>S-1;F[1]=K(C==0);R[H]=C
		return J
	if D in(q,p,'eor',Bp,'tst','bic'):
		if D=='tst':B=[Bu if a else Bw]+B;D=Bp
		H=O(B[0],1);I=O(B[1]);P=BK(B,2,E);A8=D==Bp
		def J():
			A=R[I]&E;B=P();C=(A&B if D[:3]==q else A|B if D==p else A^B if D=='eor'else A&~B)&E
			if A8:F[0]=C>>S-1;F[1]=K(C==0);F[2]=F[3]=0
			R[H]=C
		return J
	if D=='mov':
		H=O(B[0],1)
		if B[1][0]==Y:e=K(B[1][1:],0)&E;return lambda:R.__setitem__(H,e)
		I=O(B[1]);return lambda:R.__setitem__(H,R[I]&E)
	if D in(AQ,Ag,Af,'ror')and B[2][0]==Y:
		H=O(B[0],1);I=O(B[1]);X=K(B[2][1:],0)
		def J():A=R[I]&E;R[H]=A<<X&E if D==AQ else A>>X if D==Ag else N(A)>>X&E if D==Af else(A>>X|A<<S-X)&E
		return J
	if D in('ubfx','sbfx','bfi','bfxil','ubfiz',Ae,B7):
		H=O(B[0],1);I=O(B[1])
		if D in(Ae,B7):return lambda:R.__setitem__(H,(l(R[I])if D==Ae else R[I]&y)&M)
		c=K(B[2][1:]);j=K(B[3][1:]);b=(1<<j)-1
		def J():
			A=R[I]&E
			if D=='ubfx':R[H]=A>>c&b
			elif D=='sbfx':B=A>>c&b;R[H]=(B-(1<<j)if B>>j-1 else B)&E
			elif D=='bfi':R[H]=(R[H]&E&~(b<<c)|(A&b)<<c)&E
			elif D=='bfxil':R[H]=(R[H]&E&~b|A>>c&b)&E
			else:R[H]=(A&b)<<c&E
		return J
	if D in('mul','madd','msub','mneg','umulh','smulh','umull','smull'):
		H=O(B[0],1);I=O(B[1]);L=O(B[2]);X=O(B[3])if C(B)>3 else 31
		def J():
			if D=='umulh':R[H]=(R[I]&M)*(R[L]&M)>>64
			elif D=='smulh':R[H]=BI(R[I])*BI(R[L])>>64&M
			elif D=='umull':R[H]=(R[I]&y)*(R[L]&y)&M
			elif D=='smull':R[H]=l(R[I])*l(R[L])&M
			elif D=='madd':R[H]=R[X]+(R[I]&E)*(R[L]&E)&E
			elif D=='msub':R[H]=R[X]-(R[I]&E)*(R[L]&E)&E
			elif D=='mul':R[H]=(R[I]&E)*(R[L]&E)&E
			else:R[H]=-(R[I]&E)*(R[L]&E)&E
		return J
	if D in('csel',B5,Bo,'cneg','cset','cinc'):
		H=O(B[0],1)
		if D=='cset':I=L=31;W=AT[C8[B[1]]];D=B5
		elif D=='cinc':I=L=O(B[1]);W=AT[C8[B[2]]];D=B5
		elif D=='cneg':I=L=O(B[1]);W=AT[C8[B[2]]];D=Bo
		else:I=O(B[1]);L=O(B[2]);W=AT[B[3]]
		def J():
			if W():R[H]=R[I]&E
			else:R[H]=(R[L]+1 if D==B5 else-R[L]if D==Bo else R[L])&E
		return J
	if D in('sdiv','udiv'):
		H=O(B[0],1);I=O(B[1]);L=O(B[2])
		def J():
			C=R[I]&E;A=R[L]&E
			if D=='udiv':R[H]=C//A if A else 0
			else:F=N(C);B=N(A);R[H]=w(F)//w(B)*(1 if(F<0)==(B<0)else-1)&E if B else 0
		return J
	if D in(Bn,'mvn','orn','eon','negs'):
		H=O(B[0],1)
		if D in(Bn,'mvn'):P=BK(B,1,E);return(lambda:R.__setitem__(H,-P()&E))if D==Bn else lambda:R.__setitem__(H,~P()&E)
		I=O(B[1]);P=BK(B,2,E);return lambda:R.__setitem__(H,(R[I]&E|~P()&E if D=='orn'else R[I]&E^~P()&E)&E)
	if D in(AQ,Ag,Af,'ror'):
		H=O(B[0],1);I=O(B[1]);L=O(B[2])
		def J():A=R[I]&E;B=R[L]&S-1;R[H]=A<<B&E if D==AQ else A>>B if D==Ag else N(A)>>B&E if D==Af else(A>>B|A<<S-B)&E
		return J
	if D in('movz','movk'):
		H=O(B[0],1);e=K(B[1][1:],0);k=K(B[2].split(Y)[1])if C(B)>2 else 0
		if D=='movz':return lambda:R.__setitem__(H,e<<k&E)
		return lambda:R.__setitem__(H,R[H]&E&~(65535<<k)|e<<k)
	if D in('ccmp','ccmn'):
		I=O(B[0]);W=AT[B[3]];f=K(B[2][1:],0);A9=O(B[1])if B[1][0]!=Y else 0;AA=K(B[1][1:],0)&E if B[1][0]==Y else 0;AB=B[1][0]==Y
		def J():
			if W():
				A=R[I]&E;B=AA if AB else R[A9]&E
				if D=='ccmp':C=A-B&E;F[2]=K(A>=B);F[3]=K(N(A)-N(B)!=N(C))
				else:C=A+B&E;F[2]=K(A+B>E);F[3]=K(N(A)+N(B)!=N(C))
				F[0]=C>>S-1;F[1]=K(C==0)
			else:F[0]=f>>3&1;F[1]=f>>2&1;F[2]=f>>1&1;F[3]=f&1
		return J
	if D in('rbit','clz'):
		H=O(B[0],1);I=O(B[1])
		if D=='clz':return lambda:R.__setitem__(H,S-(R[I]&E).bit_length())
		return lambda:R.__setitem__(H,K(format(R[I]&E,'0%db'%S)[::-1],2))
	if D in('ldr','ldrh','ldrb','ldrsw','ldrsh','ldrsb','ldar','str','strh','strb'):
		I=4 if D=='ldrsw'else 2 if D[3:]in('h','sh')else 1 if D[3:]in('b','sb')else 4 if a else 8;H=O(B[0],D[0]=='l');T=Al(B,1)
		if D[0]=='l':
			A1=D[3:5]=='sw'or D[3:5]=='sh'or D[3:5]=='sb'
			def J():
				A=MEM.rd(T(),I)
				if A1 and A>>8*I-1:A-=1<<8*I
				R[H]=A&E if not A1 else A&M
			return J
		def J():MEM.wr(T(),I,R[H])
		return J
	if D=='ldpsw':
		H=O(B[0],1);g=O(B[1],1);T=Al(B,2)
		def J():A=T();B=l(MEM.rd(A,4))&M;C=l(MEM.rd(A+4,4))&M;R[H]=B;R[g]=C
		return J
	if D in(BA,'stp'):
		I=4 if a else 8;H=O(B[0],D==BA);g=O(B[1],D==BA);T=Al(B,2)
		if D==BA:
			def J():A=T();B=MEM.rd(A,I);C=MEM.rd(A+I,I);R[H]=B;R[g]=C
			return J
		def J():A=T();MEM.wr(A,I,R[H]);MEM.wr(A+I,I,R[g])
		return J
	if D in(h,'st64b'):
		H=O(B[0],D==h);I=O(B[1][1:B[1].index(']')].strip())
		if H&1 or H>22 or H<=I<H+8:raise Fault('ls64 reg: '+t)
		if D==h:
			def J():
				A=R[I]&M
				if A&63:raise Fault(n%A)
				for B in range(8):R[H+B]=MEM.rd(A+8*B,8)
			return J
		def J():
			A=R[I]&M
			if A&63:raise Fault(n%A)
			for B in range(8):MEM.wr(A+8*B,8,R[H+B])
		return J
	if D in('ldadd',Cv,'stadd'):
		if D=='ldadd':A3=O(B[0]);A4=O(B[1],1);T=Al(B,2);m=8 if B[0][0]==u else 4
		else:A3=O(B[0]);A4=33;T=Al(B,1);m=1 if D==Cv else 8 if B[0][0]==u else 4
		def J():A=T();B=MEM.rd(A,m);MEM.wr(A,m,B+R[A3]);R[A4]=B
		return J
	raise Fault('unsupported instruction: '+t)
Dg='b',Ar,'br',Br,d,'adr',Bt,'cbnz',Bs,B6;DA='add sub adds subs cmp cmn ccmp ccmn rbit clz sdiv udiv neg mvn orn eon movz movk and orr eor ands tst bic mov lsl lsr asr ubfx sbfx bfi bfxil ubfiz sxtw uxtw mul madd msub mneg umulh smulh umull smull csel csinc csneg cneg cset cinc ldr ldrh ldrb ldrsw ldrsh ldrsb str strh strb ldp ldpsw stp ld64b st64b ldadd stadd staddb b bl br blr ret b.cond cbz cbnz tbz tbnz adr nop'.split();DD={}
class AU:
	def __init__(A,text,ext=(),sink=0,over=G,lazy=('RTOWER',),dl=('CHAFL',)):
		A.mac={};A.sym={};A.code=[];A.txt=[];A.sg=[];A.hits=[];A.lab={};A.alt=0;A.cs=G;A.ext=X(ext);A.nl={};A.dc={};A.cls={};A.sink=sink;A.over=over or{};A.lazy=lazy;A.dl=dl;A.lz={};A.lw=[];A.by=[];A.lp={};A.bp={};A.sc=0;A.nm={};A.nn={};A.labs=[];A.ct={};A.dq=[];A.used=X();A.mm={};A.fx=0;A.da={};A.pd=G;B=[]
		for D in text.split(CK)[0].split(B4):
			C=D.strip()
			if C[:6]==B3:B.append('@seg '+C.split()[1]);continue
			if C[:6]==B1:B.append('@end');continue
			E=D.split(Ad,1)[0].strip()
			if E:B.append(E)
		F=A.parse(B);A.sig=hash((repr(a(A.mac.items())),AR(A for A in B if A[0]=='.')));A.ex(F,{})
	def parse(K,L):
		Q='.irp';M='=';F=[];B=0
		while B<C(L):
			N=L[B];B+=1;E=N.split(G,1)[0];H=N[C(E):].strip()
			if E in(Bm,Bl,Q):
				I=B;A=0
				while 1:
					D=L[I].split(G,1)[0]
					if D in(Bm,Bl,Q,'.irpc'):A+=1
					elif D in('.endm','.endr'):
						if A==0:break
						A-=1
					I+=1
				O=K.parse(L[B:I]);B=I+1
				if E==Bm:R=split(H.replace(' ',',',1));K.mac[R[0]]=[(A.split(M)[0].split(':')[0],A.split(M)[1]if M in A else G,A.endswith(':vararg'))for A in R[1:]],O
				elif E==Bl:F.append(('r',H,O))
				else:S=split(H);F.append(('i',S[0],S[1:],O))
			elif E in(Ac,Bk,Cu):
				J=[(E,H,[])];A=0
				while 1:
					P=L[B];B+=1;D=P.split(G,1)[0]
					if D in(Ac,Bk,Cu):A+=1
					elif D=='.endif':
						if A==0:break
						A-=1
					elif A==0 and D=='.elseif':J.append((Ac,P[7:].strip(),[]));continue
					elif A==0 and D=='.else':J.append((Ac,'1',[]));continue
					J[-1][2].append(P)
				F.append(('c',[(A,B,K.parse(C))for(A,B,C)in J]))
			else:F.append(('l',N))
		return F
	def sub(A,l,env):
		if'\\'not in l:return l
		return W.sub('\\\\(\\w+)(\\\\\\(\\))?',lambda m:T(env.get(m.group(1),m.group(0))),l)
	def pure(A,d):
		D=A.nm.get(d)
		if D is G:A.nm[d]=0;B=A.mac[d][1];D=A.nm[d]=2 if C(B)==1 and B[0][0]=='l'and W.fullmatch('[\\w.$\\\\()]+:',B[0][1])else K(any(A.need(B)for B in B))
		return D
	def need(A,n):
		B=A.nn.get(id(n))
		if B is G:
			C=n[0]
			if C=='l':D=n[1].split(G,1)[0];B=D in A.mac and A.pure(D)>0
			elif C=='c':B=any(A.need(D)for(B,B,C)in n[1]for D in C)
			else:B=any(A.need(B)for B in n[2 if C=='r'else 3])
			A.nn[id(n)]=B
		return B
	def ex(A,N,e):
		for C in N:
			F=C[0]
			if F=='l':A.line(C[1],e)
			elif A.sc and not A.need(C):continue
			elif F=='c':
				for(G,D,I)in C[1]:
					D=A.sub(D,e)
					if A6(D,A.sym)if G==Ac else(D in A.sym or D in A.lab)==(G==Bk):A.ex(I,e);break
			elif F=='r':
				for K in B(A6(A.sub(C[1],e),A.sym)):A.ex(C[2],e)
			else:
				for J in C[2]:H=E(e);H[C[1]]=J;A.ex(C[3],H)
	def line(A,l,e):
		H='.byte';I='.long'
		if'\\'in l:l=A.sub(l,e)
		J=A.cls.get(l)
		if J:
			if not A.sc:A.addn(J)
			return
		if l[0]=='@':
			if not A.sc:A.cs=l.split()[1]if l[1]=='s'else G
			return
		B=l.split(G,1)[0];D=l[C(B):].strip()
		if B=='.error':raise Cw('assembler .error: '+D)
		if B in('.set','.equ'):E,L=split(D);A.sym[E]=A.over[E]if E in A.over else A6(L,A.sym);A.fx+=1;return
		if B=='.altmacro':A.alt=1;return
		if B=='.noaltmacro':A.alt=0;return
		if B in(I,H)and A.pd and not A.sc:A.da[A.pd]=C(A.lw),C(A.by),C(A.dq);A.pd=G
		if B==I:
			if not A.sc:K=DT.fullmatch(D);A.lw.append(K.groups()if K else A6(D,A.sym));A.fx+=1
			return
		if B==H:
			if not A.sc:A.by+=[A6(B,A.sym)for B in split(D)];A.fx+=1
			return
		if B[0]=='.'and B[-1]!=':'and not DU.match(l):return
		F=DV.match(l)
		if F:
			if not A.sc:A.defl(F.group(1))
			l=F.group(2)
			if not l:return
			B=l.split(G,1)[0];D=l[C(B):].strip()
		if B in A.mac:A.call(B,D)
		elif not A.sc:A.add(l)
	def call(A,d,a):
		P,H=A.mac[d];J=split(a);B={}
		for(D,(K,Q,R))in h(P):
			if R:B[K]=','.join(J[D:]);break
			F=J[D]if D<C(J)else Q
			if F and F[0]=='%'and A.alt:F=T(A6(F[1:],A.sym))
			B[K]=F
		if A.sc:
			L=A.pure(d)
			if L==2:A.labs.append(A.sub(H[0][1],B)[:-1])
			elif L:A.ex(H,B)
			return
		if d in A.dl:
			if A.pd:A.da[A.pd]=C(A.lw),C(A.by),C(A.dq);A.pd=G
			A.dq.append((d,AR(B.values()),A.alt));return
		if d in A.lazy:
			M=E(A.sym);D=A.sig,d,AR(B.items());I=DD.get(D)
			if I is G:
				A.sc=1;A.labs=[]
				try:A.ex(H,B)
				finally:A.sc=0;A.sym=E(M)
				I=DD[D]=A.labs
			S=[d,B,M,I,A.alt]
			for F in I:A.lz[F]=S
			return
		D=d,AR(B.values())
		if A.sc:A.ex(H,B);return
		N=A.mm.get(D)
		if N is not G:
			for O in N:A.addn((O,O.split(G,1)[0],A5))
			return
		U=A.fx;V=C(A.code);A.ex(H,B)
		if A.fx==U:A.mm[D]=A.txt[V:]
	def defl(A,n):
		A.fx+=1;A.pd=n
		if n.isdigit():A.nl.setdefault(K(n),[]).append(C(A.code))
		else:A.lab[n]=C(A.code);A.lp[n]=C(A.lw);A.bp[n]=C(A.by)
	def add(B,l):A=DW.sub(', ',DX.sub(' ',l));C=B.cls[l]=A,A.split()[0],'#'in A and any(not DY.fullmatch(A.strip())for A in Da.findall(A));B.addn(C)
	def addn(A,c):
		B,D,E=c
		if E and'#'in B:B=DZ.sub(lambda m:Y+T(A6(m.group(1).strip(),A.sym)),B)
		if B not in A.dc or D in Dg or D[:2]=='b.':A.dc[B]=Df(B,C(A.code),A)
		A.code.append(A.dc[B]);A.txt.append(B);A.sg.append(A.cs);A.hits.append(0);A.pd=G
	def unit(A,n):
		B,D,F,H,I=A.lz[n]
		for J in H:A.lz.pop(J,G)
		K,L,M=A.cs,A.sym,A.alt;A.cs='chain';A.alt=I;A.sym=E(F);A.sym['_gid']=C(A.code)
		try:A.ex(A.mac[B][1],D)
		finally:A.cs,A.sym,A.alt=K,L,M
	def pcof(A,n,at=G):
		if n in A.lab:return A.lab[n]
		B=W.fullmatch('(\\d+)([bf])',n)
		if B:D=A.nl[K(B.group(1))];return P(A for A in D if A<=at)if B.group(2)=='b'else S(A for A in D if A>at)
		if n in A.lz:A.unit(n);return A.lab[n]
		if n in A.ext:A.lab[n]=C(A.code);A.code.append(lambda:(A for A in()).throw(Ak(n)));A.txt.append('@halt '+n);A.sg.append(G);A.hits.append(0);return A.lab[n]
		raise Fault('undefined label '+n)
	def ja(B,a):
		if a==STOPA:raise Ak(d)
		A=a-CODEB
		if A<0 or A&3 or A>>2>=C(B.code):raise Fault('branch to non-code %x'%a)
		return A>>2
	def dadr(B,l):A=B.da.get(l);return G if A is G else AC+4*(A[0]+7*B.sym[z]*A[2])+A[1]
	def cte(A,f,ell,fam,n):
		B=f,ell,fam,n
		if B not in A.ct:
			F=BF(A for A in A.mac[Ct][1]if A[0]=='r');H=A.lw;A.lw=[];I=E(A.sym);J=A.alt;A.alt=A.dq[0][2];A.sym['_n']=n
			try:A.ex(F[2],E(f=T(f),ell=T(ell),fam=T(fam)))
			finally:D=A.lw;A.lw=H;A.sym=I;A.alt=J
			assert C(D)==1;A.ct[B]=D[0][0]if D[0]else G
		return A.ct[B]
	def run(D,start,stops=(),mx=4*10**6,hooks=G):
		I=stops;E=D.pcof(start);C=D.code;J=D.hits;H=[]
		for F in I:A=D.pcof(F);H.append((A,C[A]));C[A]=lambda n=F:(A for A in()).throw(Ak(n))
		for(F,N)in(hooks or{}).items():A=D.pcof(F);K=C[A];H.append((A,K));C[A]=lambda fn=N,o=K:(fn(),o())[1]
		try:
			try:
				for P in B(mx):J[E]+=1;L=C[E]();E=E+1 if L is G else L
			except Ak as M:
				if T(M)in I:J[E]-=1
				return T(M)
			raise Fault('step limit')
		finally:
			for(A,O)in H:C[A]=O
	def counts(C):
		A={}
		for(B,D)in zip(C.sg,C.hits):
			if D and B:A[B]=A.get(B,0)+D
		return A
	def clear(A):A.use();A.hits=[0]*C(A.hits)
	def use(A):A.used|={A.split()[0]for(A,B)in zip(A.txt,A.hits)if B and A[0]!='@'}
SPB=1048576;An=SPB+512;PTB=10485760;EBB=11534336;Ao=28672<<32;ORBA=65536;GCA=69632;C9=536870912;DS=131072;DE=73728;BL=73984;AV=74240;DIRB,AD,AW,AF,g,AG,A1,BM=1<<44,2<<44,3<<44,4<<44,5<<44,30720<<32,31744<<32,32256<<32;A2=1<<60;U=1<<62;DG=[0];AH=26624<<32,27136<<32;BN=1;Ap={}
def pt_kv(A):B=A.sym;C=E(K=B[Bj],OFF=B[Cs],NMAXPOS=B[z],NULLSLOT=B[Bi],LASTADD=B[AP],SLOTN=B['SLOTN'],SPANK=B[AO],REGBYTES=B[A_]);C.update(Ap);return C
def pt_pieces(rows,kv):
	C=[];D=kv[z]-1
	for(E,A,B)in rows:
		if B-A<=D:C.append((E,A,B))
		else:
			while A<=B:F=B if B<A+D else A+D;C.append((E,A,F));A=F+1
	return C
def DH(O,rows,kv):
	A=kv;G,H=A[_B],A[Az];J=pt_pieces(rows,A);I=C(J);U=7*O[t][0]&M;Q=[]
	for D in B(0,I,2):
		K,E,V=J[D];L=E+H
		if not 0<=L<=G-3:L=H+E%3
		W=L+G*(V-E+(A[AP]if D==I-1 else 0))+A[AO]*(K%3);X=K*O[p][1]+E*O[p][0]&M;Y=K*O[t][1]+E*O[t][0]&M
		if D+1<I:
			N,F,Z=J[D+1];P=F+H
			if not 0<=P<=G-3:P=H+F%3
			R=P+G*(Z-F+(A[AP]if D+1==I-1 else 2*A[AP]))+A[AO]*(N%3);S=N*O[p][1]+F*O[p][0]&M;T=N*O[t][1]+F*O[t][0]&M
		else:R=S=T=0
		Q+=[W,8,X,R,U,Y,S,T]
	return Q
def BO(A,fl,b,ph,sl,la,mut=0):
	C=fl,b,ph,sl,la,mut;D=A.__dict__.setdefault('pc',{})
	if C in D:return D[C]
	F=A.sym[z];E=(b>>ph|b<<3-ph)&7;J=A.lw[A.lp[Bh]+la][0]
	if mut==1:E=0
	G=A.by[A.bp[Cr]+E];I=H((~E&7)>>A%3&1 for A in B(sl+1))if sl<F else 0;D[C]=J if sl>=F or G==255 or not I else A.cte(fl,la,G,I);return D[C]
def pt_mem(O,A,fl=8,tmut=0):
	F=fl;D=pt_kv(A);J=A.sym;K=Q._add_st_f3;N=O[r];H=[AW+64];E=O['c5'];E.clear();I,P,S,L=J[A0],J[Ay],J[AN],J[AE];R,V,T,W=D[A_],D[AO],D[_B],D[AP];MEM.reg=[];MEM.pg={};MEM.add(SPB-4096,SPB+8192);MEM.add(AW,AW+(1<<36));MEM.add(PTB,PTB+4096);MEM.add(EBB,EBB+(1<<24));MEM.add(BM,BM+64);MEM.wr(BM,8,T*(D[Bi]+D[AP]));MEM.wr(BM+8,8,8);MEM.wr(BM+32,8,7*O[t][0]&M)
	def X(ws):
		A=H[0]+63&~63
		for(B,D)in h(ws):MEM.wr(A+8*B,8,D)
		H[0]=A+8*C(ws);return A
	def U(s,n):
		A=0
		for C in B(n):A=K(A,s)
		return A
	def Y(u,c):A=[O[BC][K(u,U(N[1],(c+A)%3))]for A in B(3)];return A[0]*64+A[1]*8+A[2]
	def Z(a):
		A=a-DIRB>>3;B='d',A
		if B not in E:F=A&(1<<I)-1;G=A>>I&(1<<P)-1;H=A>>I+P;C=pt_rows(O,H,F,G);E[B]=X(DH(O,C,D))if C else BM
		return E[B]
	def a(a):
		D=a-AD>>3;F='e',D
		if F not in E:
			J,K=D>>L+1,D&(1<<L+1)-1;B=pt_e3(O,J,K)if J<1<<S and K<=1<<L else G;A=H[0]
			if B is G:MEM.wr(A,8,0);MEM.wr(A+8,4,1<<31);H[0]+=16
			else:
				MEM.wr(A,8,B[0]&M)
				for(N,P)in h(B[1]):MEM.wr(A+8+4*N,4,P<<I)
				MEM.wr(A+8+4*C(B[1]),4,1<<31);H[0]+=8+4*C(B[1])+4+7&~7
			E[F]=A
		return E[F]
	def c(a):
		B,A=b(a-g,80);A>>=3
		if A==0:return g+80*K(B,N[2])
		C,D=b(A-1,3);return AH[F-8]+Y(B,C)*R+8*D
	def d(a):
		C,D=b(a-AH[F-8],R);B,E=b(D>>3,V)
		if B>2:raise Fault('tb index')
		G,H=b(E,T);I,J=b(G,W);return CODEB+4*A.pcof(BO(A,F,C>>3*(2-B)&7,H%3,J,I,tmut))
	def e(a):A,B=b(a-AG>>3,729);return g+80*K(B,U(N[2],A))
	def f(a):A=a-AF>>1;B=(A+2048)//4096;C=A-4096*B;return 8+8*(3*(C%3)+B%3)
	MEM.add(DIRB,DIRB+(8<<2*I+P),Z);MEM.add(AD,AD+(8<<S+L+1),a);MEM.add(AH[F-8],AH[F-8]+512*R,d);MEM.add(g,g+58320,c);MEM.add(AG,AG+17496,e);MEM.add(A1-(1<<20),A1+(1<<20),lambda a:(a-A1>>1)%3*729);MEM.add(AF-(1<<28),AF+(1<<28),f)
def CA(O,S,p0=EBB):D='FR_L3PIN';I='FR_S3';E='FR_S2';F='FR_S1';G='FR_S0';B='FR_MU';H,C,A=O[c],O[p],O[t];return[(S[B],H[2][1]),(S[B]+8,DIRB),(S[B]+16,H[2][0]),(S[CW],C[1]),(S[CW]+8,AF),(S[CW]+16,A[1]),(S[Cq],C[2]),(S[Cq]+8,A[2]),(S['FR_E3'],AD),(S['FR_M3X'],A1),(S['FR_P2'],AG),(S['FR_MB'],AF),(S[G],2*A[0]),(S[G]+8,3*C[0]),(S[F],3*A[0]),(S[F]+8,9*A[0]),(S[E],4*A[0]),(S[E]+8,6*A[0]),(S[I],5*A[0]),(S[D],Ao),(S[D]+8,PTB)]
def DB(O,x):
	A=0
	for C in B(3,12):
		for D in B(x[C]%3):A=Q._add_st_f3(A,O[r][C])
	return A
def pt_pk(O,base,x2,x1,x0):C=O['B'];A=[base[A]+x2*C[2][A]+x1*C[1][A]+x0*C[0][A]for A in B(12)];return G if Q._bad_f3(A)else(A2+8*Q._mr_pack_a(A[:6])&M,U+8*Q._mr_pack_b(A[6:])&M)
def Dh(O,nd,kv,fl,p0=EBB):
	d=nd[u];M=[H(d[A]*O['B'][A][C]for A in B(3,12))for C in B(12)];I={};N=J=D=Q=K=R=0;S=pt_cands(O,nd);E=p0;T=[]
	for(U,i,V,W,e)in S:
		X=pt_pieces(e,kv);Y=P(1,C(X));N+=Y;R+=1-(Y&1)
		for(Z,a,f)in X:
			A=0;F=0
			for b in B(3):
				if pt_pk(O,M,U,W+Z,V+a+b)is As:F|=1<<b
			g=9 if F==0 else 3 if bin(F).count('1')==2 else 6
			for h in B(a,f+1):
				L=pt_pk(O,M,U,W+Z,V+h)
				if L:
					I[L]=I.get(L,0)+1;A+=1;c=E;E+=8
					if fl==9 and c>>15&1:D+=1;T.append(c-32768+8);E=EBB+65536*D+64
			if A:
				G=(A-1)//g
				if F&1==0:J+=(5 if fl==9 else 4)*A-1+G;K+=G-1
				else:J+=(5 if fl==9 else 4)*A+2*G;K+=2*G
				Q+=1
	return I,C(S),N,J+31*D,D,E,T,Q,K,R
def Di(O,A,nd,fl=8,p0=EBB):
	l='ball';m='L3_D3';n='L3_AB';J=nd;A3=pt_kv(A);V=J[u];A4,d,e=O[c],O[p],O[t];P=A.sym
	for A6 in[A for A in MEM.pg if A<<12<AW]:del MEM.pg[A6]
	for A7 in B(C(R)):R[A7]=0
	EM.clear();A.clear();D=lambda a,v:MEM.wr(a,8,v&M);D(An+P[n],O['A0']+H(V[A]*d[A]for A in B(4,12)));D(An+P[n]+8,O['B0']+H(V[A]*e[A]for A in B(4,12)));D(An+P[m],d[3]);D(An+P[m]+8,e[3])
	for(A9,AA)in CA(O,P,p0):D(SPB+A9,AA)
	D(SPB+400,PTB+256);D(PTB+256,EBB+65536);D(PTB+264,PTB+512);D(PTB+512,0);D(SPB+480,19088743);D(EBB,A2);D(EBB+24,0);MEM.wr(SPB+P[Bg],2,DB(O,V));D(PTB,p0);R[17]=PTB;R[26]=d[0];R[27]=e[0];R[28]=DIRB;R[29]=A4[1][0]&M;R[0]=V[3]&M;R[2]=J[BE]&M;R[6]=J['rem3'];R[7]=J['c1b']&M;R[4]=J['c0b']&M;R[30]=An;R[32]=SPB;Z,F,K,W,o,AC,AD,AE,q,Y=Dh(O,J,A3,fl,p0)
	try:a=A.run('pt_handoff3',mx=3*(40+31*F+6*K+W)+2000);r=''
	except Fault as AF:a=Ax;r=T(AF)
	L={}
	for s in EM:L[s]=L.get(s,0)+1
	b=A.hits;f=A.txt;g=H(B for(A,B)in zip(f,b)if A[0]!='@');v=b[A.lab[Cp]]-1;w=H(B for(A,B)in zip(f,b)if A=='br x0');S=Dj(A);U=A.counts();x=U.get('chain',0)+U.get(Co,0)+U.get(AM,0)+U.get(_E,0)+U.get('pt_flush_sync',0);y=U.get('e9_spill_push',0);h=Q.HT_NEW;i=z=0
	if a!=Ax and J.get(l)is not G:AG=[H(V[A]*O['B'][A][C]for A in B(3,12))for C in B(12)];A0={AH for A in J[l]if(AH:=pt_pk(O,AG,A[0],A[1],A[2]))};i=C(A0-X(L));z=C(X(L)-A0)
	AI=C(EM);AN=x-(5*(K-F)-Y)-S[Bf]*F;j=H(B for(A,B)in zip(f,b)if A=='sub x28, x0, #8, lsl #12');A1=AN==(5 if fl==9 else 4)*AI+q+14*j and y==17*j
	try:k=MEM.rd(PTB,8)==AC and N(MEM.rd(A,8)==4089 and MEM.rd(A+8,8)==19088743 for A in AD)
	except Fault:k=A5
	AO=a==AB and L==Z and i==0 and k and A1 and j==o and v==F and w==K and g==S['pre']+(S[Bv]+S[AL])*F+(5*(K-F)-Y)+S[Bf]*F+W and x+y==W+(5*(K-F)-Y)+S[Bf]*F and g==h[A8]-BN+h[AK]*F+h[AJ]*K-Y+W;return E(ok=I(AO),end=a,fault=r,leaves=C(EM),want=H(Z.values()),cands=F,rows=K,ev_c=Y,E=W,flushes=o,rows_emitting=AE,rows_skip=q,ident=I(A1),dyn=g,c_run=v,R_run=w,ball_missing=i,state_ok=I(k),extras=z,mismatch=0 if L==Z else C(X(L.items())^X(Z.items())))
def Dj(A):
	if hasattr(A,'sh'):return A.sh
	B=lambda g:H(1 for A in A.sg if A==g);D=A.lab[Cp];C=D
	while not A.txt[C].startswith(B6):C+=1
	A.sh=E(hand=B(Cn)+B(Cm)+B(Cl),sent=C-D+1,exit=B(Be),node=B(Ab),row=B(Aa),last=B(AM));A.sh['pre']=A.sh[Bd]+A.sh['sent']+A.sh['exit'];return A.sh
def Z(O,A,nodes,fl=8,tmut=0,p0=EBB,keep=0,stop=0):
	pt_mem(O,A,fl,tmut);B=E(nodes=0,ok=0,leaves=0,cands=0,rows=0,ev_c=0,E=0,dyn=0,faults=0,bad=0,flushes=0,ball_missing=0,rows_emitting=0,rows_skip=0,flavour=fl)
	for G in nodes:
		C=Di(O,A,G,fl,p0);B[v]+=1;B[D]+=C[D];B[e]+=not C[D];B['faults']+=C['end']==Ax
		for F in(C0,s,x,_C,j,Bc,Aw,'ball_missing',Cx,Bb):B[F]+=C[F]
		if not C[D]and Ck not in B:B[Ck]=C
		if keep:B.setdefault('runs',[]).append(C)
		if stop and not C[D]:break
	A.use();B[D]=B[e]==0 and B[v]>0;return B
DI,DJ,DK,m,STKB=1879048192,1895825408,1912602624,1929379840,1946157056
def DF(O,u,c):
	D=Q._add_st_f3;E=O[r];A=[]
	for F in B(3):
		C=0
		for G in B((c+F)%3):C=D(C,E[1])
		A.append(O[BC][D(u,C)])
	return A[0]*64+A[1]*8+A[2]
def pt_bmem(O,A,fl=8,cell=(0,1),bins=(0,1),add=0):
	B=A.sym;F,G,H,I=B[A0],B[Ay],B[AN],B[AE]
	if not add:MEM.reg=[];MEM.pg={}
	for(E,C)in((ORBA,16384),(STKB,8192),(C9,B['S_SIZE']+8192),(AW,1<<36),(DIRB,8<<2*F+G),(AD,8<<H+I+1),(g,58320),(AG,17496),(A1-(1<<20),2<<20),(DI,65536),(DJ,1<<19),(DK,4096),(m,4194304)):MEM.add(E,E+C)
	MEM.add(Ao,Ao+(8<<40),lambda a:D6((a-Ao>>3)+1));J=lambda n,v:MEM.wr(ORBA+B[n],8,v&M)
	for(C,D)in((Ba,O[A3][1]),('O_EK1',O[B0][1]),('O_GW0',O[BD][0]),('O_MU10',O[c][1][0]),('O_K0',O[A3][0]),('O_DA1',O[p][1]),('O_DB1',O[t][1]),('O_LUT',Ao),('O_DA0',O[p][0]),('O_DB0',O[t][0]),('O_MU21',O[c][2][1]),('O_MU20',O[c][2][0]),('O_DA2',O[p][2]),('O_DB2',O[t][2]),('O_K2',O[A3][2]),('O_EK2',O[B0][2]),('O_AE0',O[r][0]),('O_AE1',O[r][1]),('O_AE2',O[r][2]),('O_FLAV',fl-8),('O_A0',O['A0']),('O_B0',O['B0']),('O_PTRS',PTB),('O_PTR0',EBB),('O_DIR',DIRB),('O_E3',AD),('O_ARENA',AW),('O_REC',g),('O_P2',AG),('O_EMPTY',AV),('O_EMPTY3',BL),('O_SCR',C9),('O_GLB',GCA),('O_SENT',DE),('O_CELL0',cell[0]),('O_CELL1',cell[1]),('O_BIN0',bins[0]),('O_BIN1',bins[1])):J(C,D)
	for(C,D)in(('G_M3X',A1),('G_MB',AF),('G_TB8',AH[0]),('G_TB9',AH[1]),('G_LANE',DI),('G_SOFL',DJ),('G_BAD',DK),(C1,m)):MEM.wr(GCA+B[C],8,D)
def AI(A,lab,x0=0,x1=0,stops=(),hooks=G):
	for D in B(C(R)):R[D]=0
	R[28]=ORBA;R[30]=STOPA;R[32]=STKB+4096;R[0]=x0;R[1]=x1;return A.run(lab,stops=stops,hooks=hooks)
def Dk(kv,p):
	A=kv;D=[];E=A[AP]
	for F in B(600):
		C=[MEM.rd(p+8*A,8)for A in B(8)];D+=C;p+=64
		if C[0]%A[AO]//A[_B]//E==1 or C[3]%A[AO]//A[_B]//E==1:return D
def pt_pair_cost(O,A,f1,bp):
	L=pt_kv(A);e=A.sym;G=1<<e[A0];f=e[Ai];I=pt_geo(O,f1,bp);W=H(1 for(A,B,B)in I if A<=0);g=C(I)-W;D=C(I);J=E(pair_init=38,gen_neg=29*W+W//3+7,gn_to_gp=22,gen_pos=29*g+g//3+7)
	if not I:J.update(pair_post=14,pair_empty=9+10*(G//32)+2);return J
	x=not(S(B for(A,B,A)in I)>>32>=-L[Az]and P(B for(A,A,B)in I)>>32<=L[_B]-4-L[Az]);X={0};i=j=0;Y={};Z={};b={};c={};Q={}
	for(d,(A7,y,z))in h(I):
		k=y>>f&G-1
		if k:
			B=G-k;X.add(B);i+=1
			if d&1:Z[B]=Z.get(B,0)+1
			else:Y[B]=Y.get(B,0)+1
			if B not in Q:Q[B]=1
		l=z>>f&G-1
		if l:
			B=G-l;X.add(B);j+=1
			if d&1:c[B]=c.get(B,0)+1
			else:b[B]=b.get(B,0)+1
			if B not in Q:Q[B]=0 if d&1 else 1
	F=a(X);A1=C({A>>4 for A in F if A});A2=C({A>>4 for A in F if A and A>>3&1==1});J.update(pair_post=19,bp_scan=5*(G//16)+5*A1+A2+7*(C(F)-1),pair_arr_init=10)
	if x:
		m=n=o=p=0
		for(M,q)in h(F):R=(F[M+1]if M+1<C(F)else G)-q;A3=pt_rows(O,f1,q,bp);r=pt_pieces(A3,L);U=C(r);m+=8+(R&1)+2+(3*(R>>1)if R>>1 else 0)+2;n+=4;o+=11*D+22*U+2*(U&1)+6*H(1 for(B,A,C)in r if not 0<=A+L[Az]<=L[_B]-3);p+=(11 if U&1 else 8)if U else 4
		J.update(pair_arr=m+3,rows_fast=n,rows_slow=o,rows_post=p);return J
	V=C(pt_rows(O,f1,0,bp));A4=16+26*D+(D&1)+6*i+7*j+5*V+(V+1>>1)+19+4*(D&1)+(3 if not V else 10 if V&1 else 7);s=lambda K:3+(10*(K>>4)if K>>4 else 0)+4+(K>>1&7)+1+(1 if K&1 else 0)+2;T=s(F[1]if C(F)>1 else G);t=D+1>>1;u=t-1>>4
	for M in range(1,C(F)):
		K=F[M];R=(F[M+1]if M+1<C(F)else G)-K;T+=4+22*Y.get(K,0)+20*Z.get(K,0)+16*(b.get(K,0)+c.get(K,0))+Q[K];v=pt_rows(O,f1,K,bp);N=C(v)
		if N==D:T+=4*t+3+(2*u+5 if u else 0)
		else:A5={A for(A,B)in h(I)if B[0]in{A[0]for A in v}};w=H(1 for A in A5 if not A&1);A6=N-w;T+=13+(D&1)+2*D+5*w+4*A6+6*N+(N&1)+4*(D+1>>1)+5*(D>>1)+(D&1)+6+(D&1)+(2 if not N else 8 if N&1 else 5)
		T+=s(R)
	J.update(pair_inc_init=A4,pair_inc_bp=T+3);return J
def BP(O,A,keys,fl=8,stop=0):
	P=A.sym;I=pt_kv(A);L=P[A0];U=P[Ay];pt_bmem(O,A,fl);C=E(cases=0,bad=0,arrays=0,instr=0,count_dev=0,slow_pairs=0,empty_pairs=0)
	if AI(A,Cj)!=d:C[e]+=1
	if[MEM.rd(AV,8),MEM.rd(AV+8,8),MEM.rd(AV+32,8)]!=[I[_B]*(I[Bi]+I[AP]),8,7*O[t][0]&(1<<64)-1]or MEM.rd(BL,8)!=0 or MEM.rd(BL+8,4)!=1<<31 or MEM.rd(DE,4)!=1<<31:C[e]+=1;C['empty_init_bad']=1
	for(F,G)in keys:
		A.clear();V=AI(A,'pt_pair',F,G);J=A.counts();C[C2]+=1;K=V==d;C['instr']+=H(J.values())
		try:
			for Q in B(1<<L):
				R=pt_rows(O,G,Q,F);M=MEM.rd(DIRB+8*(G<<L+U|F<<L|Q),8);W=DH(O,R,I);C['arrays']+=1;K&=M==AV if not R else M!=AV and Dk(I,M)==W
				if stop and not K:break
			N=pt_pair_cost(O,A,G,F);S={A:(J.get(A,0),N.get(A,0))for A in X(J)|X(N)if J.get(A,0)!=N.get(A,0)}
			if S:C[Am]+=1;C.setdefault(Ci,(F,G,S))
			C['empty_pairs']+=not pt_geo(O,G,F);C[Ch]+=J.get('rows_slow',0)>0
		except Fault as Y:K=A5;C[Ax]=T(Y)
		C[e]+=not K
		if stop and(not K or C[Am]):break
	A.use();C[D]=C[e]==0 and C[Am]==0 and C[C2]>0;return C
def CB(O,A,cells,bins,fl=8):
	i='e3_build_last';V='e3_build_empty';W='e3_build_grow';j='cells';N=bins;k=A.sym;o=k[A0];U=k[AE];J=E(cells=0,bad=0,lists=0,empty=0,instr=0,count_dev=0);p=(1<<U)+1;N=a(X(N)|{0,p-1});u=pt_kv(A)
	for P in cells:
		pt_bmem(O,A,fl,cell=(P,P+1));AI(A,Cj);q=iter(N[1:]);v=[0]
		def r():
			A=BF(q,G)
			if A is not G:R[7]+=8*(A-1-R[9]);R[9]=A-1
		A.clear();s=AI(A,'pt_e3_build',hooks={'.Le3_nx':r});Y=A.counts();J[j]+=1;Z=s==d;J['instr']+=H(Y.values());Q=0;L=pt_e3(O,P,1<<U);l=C(L[1])if L else 0;b=max(0,min(0,L[0]+l-1)-L[0]+1)if L and L[0]<=0 else 0;m=l-b;F=E(e3_build_cell=24,e3_cell=20,e3_cell_neg=28*b+(9 if b<121 else 2),e3_cell_mid=5,e3_cell_pos=28*m+(9 if m<120 else 2),e3_cell_end=4,e3_build_bin=0,e3_build_cand=0,e3_build_grow=0,e3_build_last=0,e3_build_empty=0,e3_build_next=3*C(N)+10)
		for(t,c)in DQ(N):
			S=pt_e3(O,P,c);K=C(S[1])if S else 0;f=MEM.rd(AD+8*(P<<U+1|c),8);J['lists']+=1
			if not S:Z&=f==BL;J['empty']+=1
			else:Z&=MEM.rd(f,8)==S[0]&M and[MEM.rd(f+8+4*A,4)for A in B(K+1)]==[A<<o for A in S[1]]+[1<<31]
			if c==1<<U:
				F[At]+=2;F[W]+=2;T=K-Q
				if K:F[i]+=25+5*T+9*K
				else:F[i]+=10+5*T;F[V]+=2
			else:
				F[At]+=2
				if t==0 or K>Q:
					T=K-Q
					if K:F[W]+=29+5*T
					else:F[W]+=19+5*T;F[V]+=2;Q=K;continue
				if not K:F[At]+=1;F[V]+=2
				else:n,g=CG(K,8);F[At]+=10+(1 if n else 0);F['e3_build_cand']+=10*n+1+(4 if g&4 else 0)+1+(3 if g&2 else 0)+1+(5 if g&1 else 1)
			Q=K
		h={A:(Y.get(A,0),B)for(A,B)in F.items()if Y.get(A,0)!=B};J[Am]+=I(h)
		if h:J.setdefault(Ci,h)
		J[e]+=not Z
	A.use();J[D]=J[e]==0 and J[Am]==0 and J[j]>0;return J
def CC(O,A,fl=8,only=3):
	M=A.sym;G=Q._add_st_f3;P=O[r];pt_bmem(O,A,fl);A.clear();S=E(bad=0)
	for X in B(C(R)):R[X]=0
	R[30]=STOPA;R[32]=STKB+4096;R[0]=GCA;D=A.run('pt_wheel_static')==d
	for Y in('pt_bms_build','pt_rec_build','pt_p2_build'):D&=AI(A,Y)==d
	D&=N(MEM.rd(C9+M['S_BMS']+A,1)==O[BC][A]for A in B(729));J=[]
	for F in B(729 if only&1 else 0):
		T=[MEM.rd(g+80*F+8*A,8)for A in B(10)];J.append(T[0]==g+80*G(F,P[2]))
		for U in B(3):J+=[T[1+3*U+A]==AH[fl-8]+DF(O,F,U)*M[A_]+8*A for A in B(3)]
	D&=N(J)
	for V in B(3 if only&2 else 0):
		for F in B(729):
			L=0
			for Z in B(V):L=G(L,P[2])
			D&=MEM.rd(AG+8*(V*729+F),8)==g+80*G(F,L)
	W=A.counts();A.use();S.update(ok=I(D),instr=H(W.values()),counts=E((A,W.get(A,0))for A in('wheel_static','ladd','bms_build','rec_build','p2_build')),bad=K(not D));return S
def CD(O,A):
	F=A.sym;pt_bmem(O,A);D=F[Cg];B=[]
	for(G,H,I)in((Ba,D,0),(Ba,D+1,1),('O_EK1',(1<<39)-1,3),('O_EK2',(1<<39)-1,5),('O_GW0',1<<63,4)):pt_bmem(O,A);MEM.wr(ORBA+F[G],8,H);AI(A,Cf);B.append(R[0]==I)
	pt_bmem(O,A);AI(A,Cf);B.append(R[0]==0);return E(ok=N(B),cases=C(B),CHK_K1=D)
def CE(A,rows=6,only=3):
	J=rows;F=only;K=A.sym;G=K['M3XR'];O=K['MBT0'];MEM.reg=[];MEM.pg={};P=AF-2*(4096*O+2048);D=1;A.clear()
	for(Q,L)in((GCA-4096,16384),(STKB,8192),(A1-2*G-256,4*G+512),(m,4194304),(P,J*8192+4096)):MEM.add(Q,Q+L)
	for(L,S)in(('G_M3X',A1),('G_MB',AF),(C1,m)):MEM.wr(GCA+K[L],8,S)
	for M in B(C(R)):R[M]=0
	R[30]=STOPA;R[32]=STKB+4096;R[0]=GCA
	if F&1:D&=A.run('pt_m3x_build')==d and N(MEM.rd(A1+2*A,2)==A%3*729 for A in B(-G,G))
	if F&2:
		for M in B(C(R)):R[M]=0
		R[30]=STOPA;R[32]=STKB+4096;R[0]=GCA;D&=A.run('pt_mb_build',stops=(C3,))==C3;D&=N(MEM.rd(m+2*(4096*A+C),2)==8+8*(3*((C-2048)%3)+A)for A in B(3)for C in B(4096));R[10]=J;D&=A.run(C3)==d;D&=N(MEM.rd(P+2*(4096*A+C),2)==8+8*(3*((C-2048)%3)+(A-O)%3)for A in B(J)for C in B(4096))
	T=A.counts();A.use();return E(ok=I(D),instr=H(T.values()),m3x_entries=2*G if F&1 else 0,mb_blocks_entries=12288 if F&2 else 0,mb_copy_rows=J if F&2 else 0)
def Dl(O,A,npairs=10,ncells=2,nbins=24,seed=1):
	X=npairs;K=A.sym;Y,R,Z,S=K[A0],K[Ay],K[AN],K[AE];L=random.Random(seed);G=[]
	for f in B(X):g=L.randrange(1<<Y);h=L.randrange(1<<R);G.append(H(pt_pair_cost(O,A,g,h).values())+8)
	M=H(G)/C(G);i=H((A-M)**2 for A in G)/(C(G)-1)/C(G);F=[]
	for f in B(ncells):
		a=L.randrange(1<<Z);j=[L.randrange(1<<S)for A in B(nbins)];N=[]
		for k in j:
			D=pt_e3(O,a,k);b=C(D[1])if D else 0
			if not b:N.append(8)
			else:c,T=CG(b,8);N.append(18+(1 if c else 0)+10*c+(4 if T&4 else 0)+(3 if T&2 else 0)+(5 if T&1 else 1))
		D=pt_e3(O,a,1<<S);I=C(D[1])if D else 0;U=max(0,min(0,D[0]+I-1)-D[0]+1)if D and D[0]<=0 else 0;d=I-U;l=63+28*U+(9 if U<121 else 2)+28*d+(9 if d<120 else 2)+29*(I+1)+5*I+13+(19+9*I if I else 6);F.append(l+(1<<S)*H(N)/C(N))
	V=H(F)/C(F);m=H((A-V)**2 for A in F)/(C(F)-1)/C(F)if C(F)>1 else .0;P=1<<Y+R;Q=1<<Z;W=120811+8*(1<<R)+7+P*M+Q*V;e=(P*P*i+Q*Q*m)**.5;return E(pairs_sampled=X,mean_pair=J(M),est=J(W),se=J(e),pair_part=J(P*M),e3_part=J(Q*V),log2_est=J(log2(W),3),log2_bound=J(log2(W+3*e),3))
def Dm(O,A):
	D=A.sym;pt_bmem(O,A);MEM.add(SPB-4096,SPB+8192)
	for G in B(C(R)):R[G]=0
	R[28]=ORBA;R[30]=STOPA;R[32]=SPB;MEM.wr(SPB+D[Bg],2,4660);F=A.run('pt_frame_init')==d;F&=N(MEM.rd(SPB+A,8)==B&M for(A,B)in CA(O,D))and MEM.rd(SPB+D[Bg],2)==0;F&=[R[16],R[17],R[26],R[27],R[29],R[28]]==[Ao,PTB,O[p][0],O[t][0],O[c][1][0]&M,DIRB];A.use();return E(ok=I(F),slots=C(CA(O,D))+1)
Aq=29184<<32,29440<<32
def BQ(A,fl=8,regs=(5,300),full=1):
	V=regs;O=full;G=fl;F=A.sym;P=F[z];K=F[Bj];D=F['SLOTN'];Q=F[A_];Y={};MEM.reg=[];MEM.pg={};l=42*P+3;S=AC+4*l;J=1;L=lambda l:Y.setdefault(l,C(Y)+1)
	def n(a):
		B=a-AC>>2
		if B>=42*P:return 4*L(A.lw[A.lp[Bh]+B-42*P][0])
		C,E=b(B,P);C,F=b(C,7);G,H=b(C,3);D=A.cte(8+G,H,F,E+1);return 4*L(D)if D else 0
	MEM.add(AC,S,n);MEM.add(S,S+16,lambda a:A.by[a-S])
	for(Z,W)in((GCA-4096,16384),(STKB,8192),(m,4194304),(Aq[0],512*Q),(Aq[1],512*Q)):MEM.add(Z,Z+W)
	for(W,o)in((C1,m),('G_TB8',Aq[0]),('G_TB9',Aq[1])):MEM.wr(GCA+F[W],8,o)
	for M in B(C(R)):R[M]=0
	R[30]=STOPA;R[32]=STKB+4096;R[0]=GCA;R[1]=G-8;A.clear();a=Ce if O else'pt_tb_fb';J&=A.run('pt_tb_build',stops=(a,))==a;X=random.Random(G)
	for N in B(8):
		for c in B(3):
			for d in B(D):J&=MEM.rd(m+8*((N*3+c)*D+d),8)==AC+4*L(BO(A,G,N,0,d,c))
	e=0
	if O:
		for N in B(8):
			for M in B(3*D):
				for T in(0,X.randrange(K),X.randrange(K),K-1):J&=MEM.rd(m+65536+8*((N*3*D+M)*K+T),8)==AC+4*L(BO(A,G,N,T%3,M%D,M//D));e+=1
		f,p=R[0],R[1]
		for U in V:
			g=[0]
			def q():
				g[0]+=1
				if g[0]==1:R[5]=U;R[0]=f+U*Q
				else:raise Ak(Cd)
			R[0]=f;R[1]=p;J&=A.run(Ce,hooks={'.Lrg_r':q})==Cd
			for h in B(3):
				r=U>>3*(2-h)&7
				for s in B(800):i=X.randrange(F[AO]);j,T=b(i,K);J&=MEM.rd(Aq[0]+U*Q+8*(h*F[AO]+i),8)==AC+4*L(BO(A,G,r,T%3,j%D,j//D))
	k=A.counts();A.use();return E(ok=I(J),instr=H(k.values()),counts=E((A,k.get(A,0))for A in('tb_driver','tb_chb3','tb_fb','tb_regions')),chb3_entries=24*D,fb_entries_checked=e,regions=BG(V)if O else[],region_entries_checked=2400*C(V)if O else 0,flavour=G)
CF=K(J(1764*364.**2*SB.G_SC))
def AX(txt,seg=G,mac=G):
	H=W.compile(Cc);E=[];C=G;D=0
	for F in txt.split(B4):
		A=F.strip()
		if A[:6]==B3:C=A.split()[1];continue
		if A[:6]==B1:C=G;continue
		if A.startswith('.macro '):D=A.split()[1]
		elif A=='.endm':D=0
		B=F.split(Ad,1)[0].rstrip()
		if(seg and C==seg or mac and D==mac)and B.strip()and not B.endswith(':')and not B.strip().startswith('.')and H.match(B):E.append(B.strip())
	return E
def DL(txt):
	F=W.compile(Cc);C={};A=G
	for E in txt.split(B4):
		D=E.strip()
		if D[:6]==B3:A=D.split()[1];C.setdefault(A,0);continue
		if D[:6]==B1:A=G;continue
		B=E.split(Ad,1)[0].rstrip()
		if A is G or not B.strip()or B.endswith(':')or B.strip().startswith('.'):continue
		if F.match(B):C[A]+=1
	return C
def BR(d,fn='kernels_pt.s',txt=G,H=G):
	M='ROWDISP_EVEN';O='ROWDISP_ODD';L=txt;H=H or Q.HT_NEW;C=(L if L is not G else Aj.ko(d+'/'+fn).read()).split(CK)[0];B=DL(C);P=Q.count_kernel_segments(d+'/'+fn)if L is G else G;V=AX(C,Ab);R=1+BF(A for(A,B)in h(V)if B.startswith(B6));S=B[Cn]+B[Cm]+B[Cl];A=E(row=B[Aa],node_L2=B[Ab],last_tail=B[AM],node=B[Ab]+B[AM],hand_segments=S,sentinel=R,exit=B[Be],jump_in=BN,hand=BN+S+R+B[Be],empty_patch=B[Ab]+B[Aa]+B[AM]);A[Cb]=AX(C,mac='ROWDISP')==AX(C,Aa)and AX(C,AM)==['b .Lp_top2']and AX(C,Co)==AX(C,mac=O)and AX(C,_E)==AX(C,mac=M)and len(AX(C,mac=O))+len(AX(C,mac=M))==2*len(AX(C,Aa))and Ca in C;F=J=0
	for T in Aj.ko(d+CZ):
		K=T.strip()
		if K.startswith(B3):J=K.split()[1]=='body_3';continue
		if K.startswith(B1):J=0
		if J and K.startswith('stp x6, x7, [sp, #336]'):F=1
		if J and F and W.match('\\s+[a-z][a-z0-9.]*\\b',T.split(Ad,1)[0].rstrip()):F+=1
	A[BZ]=F-1 if F else 0;X,Y=Q.fp_prices_from_kernels(d+CZ);U=Y['top_2'];A[CY]=X[2]-U-A[BZ]+A[Bd];A[CX]=P is G or N(P.get(A,0)==B for(A,B)in B.items());A['charged']=E(row=H[AJ],cand=H[AK],hand=H[A8],source='v20_lat_b2.HT_NEW');A[D]=I(A[AL]==H[AJ]and A[Bv]==H[AK]and A[Bd]==H[A8]and A['empty_patch']==A[Bv]+A[AL]and A[BZ]==Q.PT_OLD_HAND and A[CY]==Q.FP_CL[2]-U-Q.PT_OLD_HAND+H[A8]and A[CX]and A[Cb]);A['segment_ops']={A:B for(A,B)in a(B.items())if A[:2]in('ha','no','ro','l3','nu')};return A
def Dn(t,old,new,n=1):A=old;assert t.count(A)==n,A;return t.replace(A,new)
Do=__import__('pt_pop').PT_MUT
def _ps(d):C=Aj.ko(d+B_).read();A=Aj.ko(d+CZ).read();B=A.index('//@seg e9_spill_push');D=A.index(_D,B)+6;return C.replace(CK,'\n'+A[B:D]+'\n'+CK,1)
def Dp(d,O,nodes,keys,cells,bins,e,n1,fl_nodes=G):
	W=fl_nodes;R=nodes;X=_ps(d);M=[];l=G
	for(S,B,b,c,*f)in Do:
		g=time.time();P=Dn(X,b,c,*f);K=E(name=S,test=B)
		try:
			if B==Av:A=BR(d,txt=P)[D]
			else:
				F=AU(P,ext=(AS,AB),sink=B in(L,BY))
				if B==L:A=Z(O,F,R,8,stop=1)[D]
				elif B==CJ:A=Z(W[0],F,W[1],8,stop=1)[D]
				elif B==BY:A=Z(O,F,R[:2],9,p0=EBB+32768-24,stop=1)[D]and DP(F)[D]
				elif B==AZ:A=BP(O,F,keys,stop=1)[D]
				elif B=='t3e':A=CB(O,F,cells,bins)[D]
				elif B==BX:A=CC(O,F,only=1 if'block c=1'in S else 2)[D]
				elif B=='t3t':A=BQ(F,8,())[D]
				elif B=='t3t2':A=BQ(F,8,(300,))[D]
				elif B=='t3w9':A=CC(O,F,9,only=1)[D]
				elif B=='t3g1':A=CE(F,2,1)[D]
				elif B=='t3g2':A=CE(F,2,2)[D]
				else:A=CD(O,F)[D]
		except(Fault,KeyError,Cw,IndexError,TypeError,StopIteration,AssertionError)as h:A=A5;K['exception']=type(h).__name__
		K[BW]=not A;K['sec']=J(time.time()-g,3);M.append(K)
	T=AU(X,ext=(AS,AB),sink=1);A=Z(O,T,R,8,tmut=1,stop=1)[D];M.append(E(name='bad_f3 table control',test=L,caught=not A));Y=E(Q.HT_NEW)
	for(U,P)in((AJ,4),(AK,22),(A8,31)):a=E(Y);a[U]=P;M.append(E(name='%s %d->%d'%(U,Y[U],P),test=Av,caught=not BR(d,H=a)[D]))
	for(S,i,j)in(('rho-bin top->bot',2,0),('E3 bin -1',3,0),('extents drop (INFO)',1,1)):K=BH(O,n1,e,i,kv=pt_kv(T));M.append(E(name=S,test=A4,caught=not K[D],missed=K[AA],informational=I(j)))
	K=BH(O,n1,e//5,kv=pt_kv(T));M.append(E(name='cert eps/5',test=A4,caught=not K[D],over_eps=K[A9]));k=E(O,DA=[Q._mr_da(A[:6])for A in O['B']],DB=[Q._mr_db5(A[6:])for A in O['B']],A0=Q.A_OFF_MR,B0=Q.B_OFF_MR<<5);M.append(E(name='v20_lat_b2 units',test=L,caught=not Z(k,T,R,8,stop=1)[D]));V=[A for A in M if not A.get('informational')];return E(mutants=M,n=C(V),n_caught=H(A[BW]for A in V),all_caught=N(A[BW]for A in V))
def DM(pb):
	import fd_bounds as O;C=Q.M;A=(1<<pb)+1
	while 1:
		if C._isp(A):
			D=Q._find_root_h(A)
			if D is not G:
				P=Q._eval_poly(C.W_COEFFS,D,A);J=-((C.U_BN254+1)%A*P+2)%A
				if J!=0:
					K=Q._sqrt_mod(pow(J,-1,A),A)
					if K>0:break
		A+=2
	R=pow(3,-1,A);E=[1]
	for S in B(5):E.append(E[-1]*D%A)
	L=[H(C.ZK_NUM[D][A]*E[A]for A in B(6))*R%A for D in B(6)];M=L+[-K*B%A for B in L];T=pow(M[0],-1,A);F=[[A]+[0]*11]
	for N in B(1,12):
		I=-M[N]*T%A
		if I>A//2:I-=A
		F.append([I if A==0 else 1 if A==N else 0 for A in B(12)])
	S,U,V=Q.DESC.bareiss_lll_12d(F,O.G6,1764,1000,A5,13,50,((3,8),(1,2),(11,20),(3,5),(13,20),(7,10),(3,4),(4,5),(27,32),(7,8),(9,10),(23,25),(15,16)),True);return A,F,U,V,CF
def Dq(orbs,k):A=orbs;D=a(B(C(A)),key=lambda i:A[i][0]);E=C(D);return[A[D[S(E-1,(2*B+1)*E//(2*k))]]for B in B(k)]if k>1 else[A[D[E//2]]]
def Dr(A):D='9';E='8';F=A.sym[z];G=A.mac['CHAFL'][1];H=BF(A for A in A.mac[Ct][1]if A[0]=='r');return I([A[1]for A in A.dq]==[(E,'0'),(E,'1'),(E,'2'),(D,'0'),(D,'1'),(D,'2')]and[A[1]for A in G]==['CHAFAM \\f, \\ell, %d'%A for A in B(7)]and A6(H[1],A.sym)==F and A.da.get('ct_base')==(0,0,0)and A.da.get(Bh)==(0,0,6)and A.da.get(Cr)==(3,0,6)and C(A.by)==8 and A.by[7]==255)
def DN(A,g=G):g=g or k;return N(A.sym.get(B)==C for(B,C)in g.items())and Dr(A)
def AY(t,q,ks):
	for A in ks:t[A]=t.get(A,0)+q[A]
def DO(orbs):A=E(pt_gate_pct=PT_GATES[PT_G]/100,pt_gate_b_pct=PT_GATE_B/100,stor_bound_eps_or_max_pct=float(SB.EPS_OR_MAX)*100,ok=Fr(PT_GATES[PT_G],10000)<=SB.EPS_OR_MAX and Fr(PT_GATE_B,10000)==SB.EPS_OR_MAX);return A,E(orbit_T_is_production=N(A[4]==CF for A in orbs),ok=N(A[4]==CF for A in orbs))
def DP(A,d=G):
	assert EBB%65536==0;K=EBB;S=EBB+65536;F=EBB+131072;n=EBB+262144;H=A2+800;W=A2+808;L=A2+1600;X=A2+2400;MEM.reg=[];MEM.pg={};MEM.add(SPB-4096,SPB+8192);MEM.add(K,K+(1<<21));MEM.add(PTB,PTB+4096);MEM.wr(K,8,H);MEM.wr(K+24,8,1);MEM.wr(S,8,W);MEM.wr(S+24,8,2);MEM.wr(F,8,0);MEM.wr(F+24,8,0);MEM.wr(SPB+480,8,19);MEM.wr(SPB+400,8,PTB+256);MEM.wr(PTB+256,8,n);MEM.wr(PTB+264,8,PTB+512);MEM.wr(PTB+520,8,0);MEM.wr(PTB+528,8,0);V.clear();V[H]=K+64;V[W]=S+64;V[L]=F+64;V[X]=F+64;BJ[0]=1;O={1:{},2:{}};P={1:{},2:{}};import struct as c
	try:
		def G(a,b):
			for D in B(C(R)):R[D]=0
			R[1]=8;R[2]=a;R[5]=b;R[32]=SPB+A.sym['FR_MU'];A.run('.Lpt91_0_1',stops=(CL,),mx=96)
		V[L]=F+64+32696;G(H,U+8);G(H,U+16);G(W,U+24)
		for Y in B(3):G(X,U+8*(10+Y))
		G(L,U+32704);e=V[L]==F+32768 and MEM.rd(F+32760,8)==U+32704 and MEM.rd(PTB+520,8)==0;G(L,U+32712);f=V[L]==F+64 and MEM.rd(F+32768,8)==U+32712 and MEM.rd(PTB+520,8)==0 and MEM.rd(F+24,8)==0 and V[X]==F+88 and V[H]==K+80;G(L,U+32720);g=V[L]==F+72 and MEM.rd(F+64,8)==U+32720 and MEM.rd(K+64,8)==U+8 and MEM.rd(S+64,8)==U+24;T={1:K,2:S}
		for(D,N,o)in((1,H,(1,10001)),(2,W,(20001,))):
			V[N]=T[D]+64
			for M in o:
				Z=T[D];G(N,U+8*M);P[D][U+8*M]=19
				for Y in B(1,4087):h=U+8*(M+Y);i=Z+64+8*Y;p=MEM.pg.setdefault(i>>12,CH(4096));c.pack_into('<Q',p,i&4095,h);P[D][h]=19
				V[N]=Z+64+32696;G(N,U+8*(M+4087));G(N,U+8*(M+4088));P[D][U+8*(M+4087)]=19;P[D][U+8*(M+4088)]=19;Q=V[N]-64;assert Q%65536==0 and Q!=Z and Q+64>>15&1==0 and MEM.rd(Q,8)==N and MEM.rd(Q+24,8)==D and MEM.rd(Z+32768,8)==U+8*(M+4088);T[D]=Q
		G(H,U+240008);G(H,U+240016);G(X,U+7992);j=MEM.rd(T[1],8)==H and(V[H]-(T[1]+64))//8==2 and MEM.rd(F,8)==0;a={}
		for D in(1,2):
			J=MEM.rd(PTB+512+8*D,8);a[D]=0
			while J:
				assert J%65536==0 and MEM.rd(J+8,8)==4089 and MEM.rd(J+16,8)==19 and MEM.rd(J+24,8)==D;a[D]+=1
				for k in B(64,32776,8):l=c.unpack_from('<Q',MEM.pg[J+k>>12],J+k&4095)[0];O[D][l]=O[D].get(l,0)+19&255
				J=MEM.rd(J+32,8)
		m=a=={1:2,2:1}and O[1]==P[1]and C(O[1])==8178 and O[2]==P[2]and C(O[2])==4089;b=__import__('v25_verify').verify_fb_swap(d)if d else True;return E(ok=I(e and f and g and j and m and b),align_64k=True,hit_4088_ok=I(e),hit_4089_dummy_no_wake_ok=I(f),hit_4090_reset_ok=I(g),oob_isolation_and_tail_ok=I(j),multi_node_reuse_ok=I(m),fallback_e2e_ok=I(b),nzcv_final_row_flush_ok=I(b),hooks_used=0)
	finally:BJ[0]=0;V.clear()
def pt_light(d,orbs=G):
	try:return Ds(d,orbs)
	except A as B:return E(ok=A5,error=type(B).__name__+': '+T(B)[:300],prices=E(ok=A5))
def Ds(d,orbs=G,n1=6,n2=2):
	g='t2_tierB';R=orbs;import fd_bounds as t;l=t.main()['delta1_levels_11_to_2'];assert Fr(D3,1<<64)>=Fr(l)*(1+Fr(1,1<<50)),'PT_D1 below fd_bounds delta1';F=time.time();d=T(d);u=R is G and C(Q.PT_ORB)in(128,256);R=R or BG(Q.PT_ORB)or[DM(A)for A in(47,54,60)];A=E(geometry=E(k),orbits=C(R));K={};A['fd_delta1']=l;A[n],A[q]=DO(R);A[BV]=w=D4(R);K[BV]=time.time()-F;F=time.time();A[BU]=y=BR(d);K[BU]=time.time()-F;F=time.time();S=AU(_ps(d),ext=(AS,AB),sink=1);Y=AU(_ps(d),ext=(AS,AB),sink=1,over=k_B);A0=pt_kv(S);K['asm']=time.time()-F;F=time.time();H=E(nodes=0,E=0,N=0,miss=0,over=0,rows=0,cands=0,maxover_ppm=0,empty_nodes=0,cands_P=0,rows_P=0,rows_exec=0,per_orbit=[])
	for(b,A1)in h(Dq(R,3)):
		M=pt_orb(A1);A2=k_B if M[_A]>=PT_SPLIT else k;AJ,(c,m),A3=pt_cert(M['d'],M[Ah],M[q],gate=1<<64,geo=A2);e=D8(M,n1,1+b);W=BH(M,e,c,kv=A0);AY(H,W,(v,j,'N',AA,A9,x,s,Bx,B8,B9,BB));H[o]=P(H[o],W[o]);H[i].append(E(log2p=J(log2(M[_A]),2),eps_cert_pct=J(c*100/m,4),E=W[j],size_biased=[W[By][A]for A in(x,s,'extra')],ok=W[D]))
		if b==1:O,A5,f,A6=M,c,e,A3
		if b==2:p,A8=M,e
	H[D]=H[AA]==0 and H[A9]==0 and H[j]>0 and N(A[D]for A in H[i]);A[A4]=C6(H);A['orbit']=E(log2p=J(log2(O[_A]),3),eps_cert_pct=J(A5*100/m,5),checks=A6);K[A4]=time.time()-F;F=time.time();U=Y if O[_A]>=PT_SPLIT else S;A[L]=AC=Z(O,U,f[:n2],8);A[L][CV]=AD=DN(S)and DN(Y,k_B);A[g]=Z(p,Y if p[_A]>=PT_SPLIT else S,A8[:1],8);A['t2_e9']=AF=Z(O,U,f[:1],9,p0=EBB+32768-24);K[L]=time.time()-F;F=time.time();Ap[z]=7
	try:A[BT]=r=Z(O,U,f[:1],8);r[CU]=7
	finally:Ap.clear()
	K[BT]=time.time()-F;F=time.time();X=random.Random(5);AG=[(X.choice([0,1,X.randrange(1024),1023]),X.randrange(1<<Dt(U)))for A in B(2)];U.sink=0;V=U;A[A7]=E(gate=CD(O,V),pairs=BP(O,V,AG),e3=CB(O,V,[X.randrange(1<<V.sym[AN])],[X.randrange((1<<V.sym[AE])+1)for A in B(8)]));A[A7][D]=N(A[D]for A in A[A7].values());U.sink=1;K[A7]=time.time()-F
	if u:import pt_pop as AH;F=time.time();A[Au]=AH.pp_light(d,S.sym[Cg]);K[Au]=time.time()-F
	A[CT]=a(S.used|Y.used|V.used);A[CS]=E((A,J(B,3))for(A,B)in K.items());A[CI]=AI=DP(S,d);A[D]=I(w[D]and y[D]and H[D]and AC[D]and A[g][D]and AF[D]and r[D]and AD and AI[D]and A[n][D]and A[q][D]and A[A7][D]and(A[Au][D]if A.get(Au)else 1));return A
def Dt(A):return A.sym[A0]
def pt_full(d,orbs=G,hb=5,phases='all'):
	try:return Du(d,orbs,hb=hb,phases=phases)
	except A as B:import traceback as C;return E(ok=A5,error=type(B).__name__+': '+T(B)[:300],where=C.format_exc()[-400:])
def Du(d,orbs=G,seed=7,hb=5,phases='all'):
	w=hb;y=orbs;O=time.time();d=T(d);V={};AV=y is G;A6=G;A1=y;w=S(P(w,1),16)
	if AV:y=[DM(A)for A in(46,48,51,54,57,60,62,64,66)];V['gen_orbits']=time.time()-O;O=time.time();A6,A1=Q.ht_stream(w);V['stream']=time.time()-O;O=time.time()
	F=E(geometry=E(k),geometry_b=E(k_B),pt_split_log2=PT_SPLIT.bit_length()-1,orbits=C(A1),orbits_generated=AV,ht_run=w,orbits_in_T1_T3_T5=C(y));F[n],F[q]=DO(A1);F[BV]=Ak=D4(A1);F[BU]=Al=BR(d);V['cert_prices']=time.time()-O;O=time.time();t=_ps(d);m=AU(t,ext=(AS,AB),sink=1);AC=AU(t,ext=(AS,AB),sink=1,over=k_B);AD=pt_kv(m);F[CV]=Am=DN(m)and DN(AC,k_B);F['key_layout']=E(AD);AW=v,j,'N',AA,A9,x,s,Bx,B8,B9,BB;R=E(maxover_ppm=0,per_orbit=[],**{A:0 for A in AW});K=E(E8=E(nodes=0,ok=0,leaves=0,cands=0,rows=0,ev_c=0,E=0,dyn=0,bad=0,faults=0,ball_missing=0,flushes=0,rows_emitting=0,rows_skip=0),E9=G,orbits=0);b=E(K[f]);c=E(K[f]);U=[];AF=E(t1=0,t2=0)
	for(AL,An)in h(y):
		AM=time.time();X=pt_orb(An);AX=X[_A]>=PT_SPLIT;Ao=k_B if AX else k;AO=AC if AX else m;B0,(AP,Aq),B1=pt_cert(X['d'],X[Ah],X[q],gate=1<<64,geo=Ao);A2=D8(X,14,seed+AL);A=BH(X,A2,AP,kv=AD);U.append((X,A2,AP));AY(R,A,AW);R[o]=P(R[o],A[o]);R[i].append(E(log2p=J(log2(X[_A]),2),eps_cert_pct=J(AP*100/Aq,4),E=A[j],size_biased=[A[By][B]for B in(x,s,'extra')],maxover_ppm=A[o],ok=A[D]));AF[A4]+=time.time()-AM;AM=time.time();A=Z(X,AO,A2[:4],8);AY(K[f],A,[A for A in K[f]if A!=D]);K[f][D]+=A[D]and 1 or 0;K[CR]+=A[v]>0
		if AL%2==0:A=Z(X,AO,A2[:2],9);AY(b,A,[A for A in b if A!=D]);b[D]+=A[D]and 1 or 0
		if AL in(2,6):A=Z(X,AO,A2[:2],9,p0=EBB+32768-24);AY(c,A,[A for A in c if A!=D]);c[D]+=A[D]and 1 or 0
		AF[L]+=time.time()-AM
	C6(R);R[CQ]=H(Dc(U[0][0],A)for A in U[0][1][:2]);R[D]=R[AA]==0 and R[A9]==0 and R[j]>0 and R[CQ]==0 and N(A[D]for A in R[i]);F[A4]=R;V[A4]=AF[A4];V['t2_runs']=AF[L];O=time.time();Ap[z]=7
	try:p=E(K[f]);p=E((A,0)for A in p);A=Z(U[1][0],m,U[1][1][:4],8);AY(p,A,[A for A in p if A!=D]);p[D]=A[D];p[CU]=7
	finally:Ap.clear()
	K[f]['ok_orbits']=K[f].pop(D);b[CP]=b.pop(D);c[CP]=c.pop(D);K['E9']=b;K[CO]=c;K['chunked']=p;K[CN]=K.pop(CR);AQ=K[f];K[D]=AQ[e]==0 and AQ[v]>=30 and K[CN]>=8 and b[e]==0 and b[v]>0 and c[e]==0 and c[Aw]>0 and p[D]and Am;u=Q.HT_NEW;A3=E(identity='ops=(PRICE_HAND-1)+PRICE_CAND*c+PRICE_ROW*R-ev_c+E; E=(5 if E9 else 4)*L+B_delta+31*F (14 flush+17 e9_spill_push)',charged=E(PRICE_ROW=u[AJ],PRICE_CAND=u[AK],PRICE_HAND=u[A8]),sets={})
	for(AZ,A)in((f,AQ),('E9',b),(CO,c)):Ar=AZ!=f;A3['sets'][AZ]=E(hand_offs=A[v],cands_c=A[s],rows_R=A[x],ev_c=A[_C],records_L=A[C0],rows_emitting_Rg=A[Cx],rows_skip_Rs=A[Bb],flushes_F=A[Aw],E=A[j],ops=A[Bc],ok=I(A[Bc]==A[v]*(u[A8]-BN)+u[AK]*A[s]+u[AJ]*A[x]-A[_C]+A[j]and A[j]==(5 if Ar else 4)*A[C0]+A[Bb]+31*A[Aw]))
	A3[D]=N(A[D]for A in A3['sets'].values());F['accounting']=A3;K[D]=K[D]and A3[D];F[L]=K;V[BT]=time.time()-O;O=time.time();AG,Aa=U[0][0],U[-1][0];As=U[C(U)//2][0];r=random.Random(seed);Y=AU(t,ext=(AS,AB));A5=AU(t,ext=(AS,AB),over=k_B);M=E(per_orbit=[],gate=G)
	for g in(AG,Aa):l=A5 if g[_A]>=PT_SPLIT else Y;At=l.sym[A0];AR=1<<l.sym['PBITS'];Ab=[(r.choice([0,1,2,r.randrange(AR),r.randrange(AR),AR-1]),r.randrange(1<<At))for A in B(14)];Au=a({0,(1<<l.sym[AN])-1,r.randrange(1<<l.sym[AN])});Ac=[r.randrange((1<<l.sym[AE])+1)for A in B(24)]+[1,2,(1<<l.sym[AE])-1];M[i].append(E(log2p=J(log2(g[_A]),2),pairs=BP(g,l,Ab),e3=CB(g,l,Au,Ac),wheel=CC(g,l,8+C(M[i]))))
	M[n]=CD(AG,Y);M[D1]=CE(Y);M[D2]=BQ(Y,8,(300,));M[CM]=BQ(Y,9,(),0);M['frame']=Dm(AG,Y);AT=AU(t,ext=(AS,AB),over=E(KKEY=24,OFFKEY=6));M['slow_path_variant']=AH=BP(As,AT,[(r.randrange(1024),r.randrange(1<<Y.sym[A0]))for A in B(12)]+[(1023,0)]);AH[Bj]=24;AH[Cs]=6;M[D]=M[n][D]and M[D1][D]and M[D2][D]and M[CM][D]and M['frame'][D]and AH[D]and AH[Ch]>0 and N(A['pairs'][D]and A['e3'][D]and A['wheel'][D]for A in M[i])and N(A['pairs'][C2]>=14 for A in M[i]);F[A7]=M;V[A7]=time.time()-O;O=time.time();F['build_estimate']=Ae=E(declared_PT_BUILD_IR=Q.M.PT_BUILD_IR,declared_PT_BUILD_IR_B=Q.M.PT_BUILD_IR_B,declared_log2=J(log2(Q.M.PT_BUILD_IR),3),declared_b_log2=J(log2(Q.M.PT_BUILD_IR_B),3),per_orbit=[]);Av=U[C(U)//2][0]
	for g in(AG,Av,Aa):Af=Dl(g,A5 if g[_A]>=PT_SPLIT else Y);Af['log2p']=J(log2(g[_A]),2);Ae[i].append(Af)
	if phases in('all','t5'):
		AI,Ag,Ax=U[1];Ay=a(Ag,key=lambda n:(0 if H(C(pt_pieces(B,AD))for(A,A,A,A,B)in pt_cands(AI,n))>=20 else 1,C(pt_cands(AI,n))if C(pt_cands(AI,n))>=3 else 99))[:4];F['t5']=Dp(d,AI,Ay,Ab[:4],[0],Ac[:5],Ax,Ag,fl_nodes=(U[0][0],U[0][1][:4]));V['t5']=time.time()-O;O=time.time()
	else:F['t5']=E(status='not_run',how_to_run={'part':'pt','which':'t5'})
	if A6 and phases in('all','pop'):import pt_pop as Az;F[BS]=Az.pp_part(d,A6,A1,w,Y,AD,M[i][0]['wheel']['counts'],DL(t),m,A_b=A5);V[BS]=time.time()-O
	elif A6:F[BS]=E(status='not_run',how_to_run={'part':'pt','which':'pop'})
	m.use();AC.use();Y.use();A5.use();AT.use();Ai=m.used|AC.used|Y.used|A5.used|AT.used;Aj={B.group(1)for A in t.split(B4)for B in[W.match('^\\s+([a-z][a-z0-9.]*)\\b',A.split(Ad,1)[0].rstrip())]if B and not A.strip().startswith('.')};F['mnemonics_supported']=DA;F[CT]=a(Ai);F['mnemonics_in_file']=C(Aj);F['mnemonics_not_executed']=a(Aj-Ai);F[CS]=E((A,J(B,3))for(A,B)in V.items());F[CI]=A_=DP(m);F[D]=I(Ak[D]and Al[D]and R[D]and K[D]and M[D]and A_[D]and(F['t5']['all_caught']if phases in('all','t5')else 1)and F[n][D]and F[q][D]and(F[BS][D]if A6 and phases in('all','pop')else 1));return F