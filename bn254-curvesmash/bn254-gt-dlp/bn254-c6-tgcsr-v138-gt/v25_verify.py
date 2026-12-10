_I='lat_apply';_H='emit_fl_s1';_G='/kernels_v32.s';_F='t4_geom';_E='emit8_apply';_D='e9_spill_push';_C='e8_sync_ret';_B='e8_apply_end';_A='e9_owner_drain';AD=range;BX=tuple;A2=bool;A7=any;CB='emit9_last';CC='emit9_step1';_p='add_sp';AF='ldp_sp_post';_n='stp_sp_pre';AG='add_sp_sp';AI='sub_sp';_k='msr_nzcv';AJ='mrs_nzcv';AM='str_lsl3';AN='ldur_neg';AO='str_neg';AP='.Lfl_s1';AQ='.Lcont_last';AR='b .Ltop_2';_c='.Lfl_last';AS='.Lcont_s1';AT='b.pl .Lk0_top';AU='.Lk0_top';AV='.Ltop_2';BO='.Lla_ret';BP='.Ledf_dummy';A3='cbnz';At='apply_page';AK='emit_direct_flush';U='switches';BG='b1_apply_end';AW='mov_reg';AX='str_xzr_off';AY='str_off';AZ='and_dec';Ac='csel_hi';Af='sub_xzr';Ag='str_pre';Ah='stp_pre';A4='empty_rows';BH='b1_apply';A5='cbz';BI='term_pages';BN='mid_flushes';Q='subs_imm';BJ='min_page';A1='rows';BK='b1_page';BY=U;BZ='max_page';Ba=BK;Am='b1_term';Bb='b1_switch';A8='b1_row';CD='.Lchunk_loop';CE='.Lfl_g_';CF='.rept ';DV=At;CG='wheel_disp4';CH='wheel_skip2_stub';CI='emit8_step1:';CJ='emit9_step1:';CK='.Lchain_entry';CL='.Lchord_split';CM='//@end';CN='//@seg';Ai='ldr_uxtw3';Aj='ldr_sxtw3';Ak='lsl_reg';Al='mov_imm';An='sub_imm12';Ao='add_lsr';Ap='str_sp_off';Aq='ldr_sp_off';Ar='ldr_lsl3';As='ldr_off';B3='ldp_off';B4='stp_sp_off';B5='ldp_sp_off';B6='staddb';B7='staddh';B8='csel_hs';B9='sub_reg';BB='sub_imm';BC='sub_lsl';BD='add_reg';BE='add_lsl';u='str_post';s='ldr_reg';r='ldr_post';BF='stp';m='stp_post';f='ldp';e='ldp_post';Ad='kernels_v32.s';d='L';Bc=BI;A9='b1_line';A0='entries';z='pages';Bd=BJ;BQ=AV;BR=AU;BS=AT;BT='wheel_skip1_stub';BU='.Lcont_s3';BV='.Lcont_s2';BW=AS;Au=_c;b='bcc';a='tbnz';Z='tbz';AA='b';AB='adr';AC='and_imm';P='cmp_imm';x='add_imm';T=abs;Av=IndexError;Aw=KeyError;Ae=sorted;Aa='other';Ax=AR;Ay=AQ;Az='.Lfl_s3';A_='.Lfl_s2';AE=AP;B1='ret';V='subs_reg';p='add_imm12';AH=float;Ab='.Lmask0';o='ok';w=':';v=zip;t=BX;n=pow;l=dict;j=all;k=set;i=A2;h=list;g=str;Y=.0;X=max;c=enumerate;O=True;S=ValueError;R=int;N=False;J=1.;I=round;G=None;E=sum;C=len;A=AD;from builtins import eval as DW;import stor_bound as AL,math as A6,random,re;from bisect import bisect_left;from pathlib import Path;from math import log,log2,sqrt,ceil,exp;import model_bn254_v6 as M,v20_lat_b2 as L,descent_bn254_v6 as DESC;F=(1<<64)-1
def verify_v25_upgrades(seed=20261122):
	AI=seed;P=random.Random(AI);CW=M.load_data()[_F];BK,T,T,V,BL,CX=M.build_exact_int_geom(CW)
	def BM(K):
		B,E=M.QA_MAX,M.QB_MAX;F=lambda t:20*t**3-45*t**4+36*t**5-10*t**6;N=.05*(F(B)+F(E)-J);O=X(Y,J-B);G=O**3*B**3;P=J-E;H=M.B_A_SHELLS*K;C=J/H
		for D in A(1,H+1):
			I=X(P,B*((D-1)*C)**(J/3.));L=min(B,B*(D*C)**(J/3.))
			if L>I:G+=D*C*B**3*((J-I)**3-(J-L)**3)
		return G/N
	BN=BM(64);Af=BM(M.K_B1_PREF-1);CY=BN<=1.031 and(Af<=M.B1_PREF_COV if M.S_B1A_SEC>=1. else Af<=1.008 and M.B1_PREF_COV>=1.)
	for T in A(5):P.sample(A(1,1024),320);[P.randrange(0,32768)for A in A(1024)]
	u=CU(g(Path(__file__).resolve().parent/Ad),seed=AI+2);Ag=CV(g(Path(__file__).resolve().parent/Ad),seed=AI+4);BO=lat_apply_e2e(g(Path(__file__).resolve().parent/Ad),seed=AI+3);CZ=0 if u[o]and Ag[o]and BO[o]else 1;BP=u['c_hit_lo_exact'];Ca=BP<=M.C_HIT_LO and u['row_static']+u['switch_allow']<=M.C_B1_ROW and Ag['c_b1c_row_wc']<=M.C_B1C_ROW;AJ=0;Ah=0;Ai=0
	for Aj in(42,46,48):
		D=(1<<Aj)+1
		while O:
			if D&7 in(1,3)and M._isp(D):
				Ak=L._find_root_h(D)
				if Ak is not G:
					Cb=L._eval_poly(M.W_COEFFS,Ak,D);BQ=-((M.U_BN254+1)%D*Cb+2)%D
					if BQ!=0:
						BR=L._sqrt_mod(n(BQ,-1,D),D)
						if BR>0:break
			D+=2
		Cc=n(3,-1,D);Al=[1]
		for T in A(5):Al.append(Al[-1]*Ak%D)
		Cd=[E(M.ZK_NUM[B][A]*Al[A]for A in A(6))*Cc%D for B in A(6)];Ce=-n(BR,-1,D)%D;AK=[A*Ce%D for A in Cd];U=AK[0];m=[];BS=[]
		for DQ in A(32):Cf=[P.randint(-300,300)for A in A(5)];Cg=P.randint(-200,150);v=[[Cg+A]+Cf for A in A(32)];BS.append(v);m.extend(v)
		Ch=lambda v:A6.sumprod(L._mv6(BK,v),v);BT=Ae(A(C(m)),key=lambda idx:(Ch(m[idx]),m[idx]));BU=[0]*C(m)
		for(Z,Am)in c(BT):BU[Am]=Z
		BV=[-1]*C(m);BW=0
		for v in BS:
			Ci=v[0];AL=E(Ci[A]*AK[A]for A in A(6))%D
			for W in v:
				Z=BU[BW];BW+=1;BV[Z]=AL;w=E(W[A]*AK[A]for A in A(6))%D
				if AL!=w:AJ+=1
				Ah+=1;p=AL+U;AL=p-D if p>=D else p
		for(Z,Am)in c(BT):
			W=m[Am];w=E(W[A]*AK[A]for A in A(6))%D
			if BV[Z]!=w:Ai+=1
	Cj=546.1*sqrt(M.QA_MAX)*sqrt(196608./753729.);AM=20000;Ck=E(5.*((A+.5)/AM)**4*sqrt(J-((A+.5)/AM)**2)for A in A(AM))/AM;BX=2.*Cj*Ck;BY=J+2.*E(((A/AH(M.B_A_SHELLS))**(J/3.))**2.5 for A in A(1,M.B_A_SHELLS));BZ=BX/BY
	if not BZ>=34.:AJ+=1
	Ba=V[3]==[0,0,0,0,-1,0]and V[4]==[0,0,0,0,0,-1]and V[5]==[0,0,0,1,0,0];x=0;An=0
	for T in A(450):
		q=[P.randint(-300,300)for A in A(6)];y=[P.randint(-400,400)for A in A(6)];W=q+y;Ao=[];Ap,Aq=q[:],y[:]
		for T in A(3):
			for Cl in(1,-1):
				for Cm in(1,-1):Ao.append([Cl*A for A in Ap]+[Cm*A for A in Aq])
			Ap=L._mv6(V,Ap);Aq=L._mv6(V,Aq)
		Cn=q[3]-q[4]+q[5];Ar=L._mv6(V,q)
		if Ar[3]-Ar[4]+Ar[5]!=Cn:x+=1
		U=L._cone_of(W)
		if U>=0:
			Bb,Bc=L._canon_cone_ref(t(W[:6]),t(W[6:]),V,BL);Co=h(Bb)+h(Bc);Bd=[A for A in Ao if A[3]-A[4]+A[5]>0 and A[3]>-A[4]and A[3]>A[5]and A[6]>0]
			if C(Bd)!=1 or Bd[0]!=Co:x+=1
			for z in Ao:
				Cp,Cq=L._canon_cone_ref(t(z[:6]),t(z[6:]),V,BL)
				if(Cp,Cq)!=(Bb,Bc):x+=1
			An+=1
	As=R(I(1764*572.**2*CX));Cr=1<<38;AN=Y;At=0;Au=1<<64
	for Aj in(47,52,56,61):
		H=(1<<Aj)+1
		while O:
			if H&7 in(1,3)and M._isp(H):
				Av=L._find_root_h(H)
				if Av is not G:
					Cs=L._eval_poly(M.W_COEFFS,Av,H);Be=-((M.U_BN254+1)%H*Cs+2)%H
					if Be!=0:
						Bf=L._sqrt_mod(n(Be,-1,H),H)
						if Bf>0:break
			H+=2
		Ct=n(3,-1,H);Aw=[1]
		for T in A(5):Aw.append(Aw[-1]*Av%H)
		Bg=[E(M.ZK_NUM[B][A]*Aw[A]for A in A(6))*Ct%H for B in A(6)];Bh=Bg+[-Bf*A%H for A in Bg];Cu=n(Bh[0],-1,H);Bi=[[H if A==0 else 0 for A in A(12)]]
		for Bj in A(1,12):
			Ax=-Bh[Bj]*Cu%H
			if Ax>H//2:Ax-=H
			Bi.append([Ax if A==0 else 1 if A==Bj else 0 for A in A(12)])
		T,a,T=DESC.bareiss_lll_12d(Bi,BK,1764,1000,N,13,50,((3,8),(1,2),(11,20),(3,5),(13,20),(7,10),(3,4),(4,5),(27,32),(7,8),(9,10),(23,25),(15,16)),O);Cv=((a[0]*As<<38)+a[1]-1)//a[1];Bk=(a[2]<<38)//(a[1]*As);Au=min(Au,Bk);AO=[0]*12
		for A0 in A(11,-1,-1):Cw=A6.isqrt((a[A0]*As+a[A0+1]-1)//a[A0+1])+1;AO[A0]=Cw+E((AO[A]+1)//2 for A in A(A0+1,12))
		Cx=E(AO[A]for A in A(2,12))+1;Ay=2*AO[1]+2;Cy=(2*Ay*Cx*Bk>>32)+2;Cz=Cr+Cy+Ay*Ay;Bl=(Cz*Cv>>64)+1
		if Bl>=1<<40:At+=1
		AN=X(AN,log2(Bl))
	r=0;C_=1<<40;Bm=0
	for D0 in(0,1,17,(1<<34)-1):
		AP=C_+(D0<<15)+8;Az=AP+56
		for D1 in A(1,4100):
			AQ=Az;Az+=8
			if not(AP+56<=AQ and AQ+8<=AP+16384):r+=1
			Bn=AQ>>14&1;D2=D1%2041==0
			if i(Bn)!=D2:r+=1
			if Bn:
				Bo=AQ-16384+8
				if Bo!=AP:r+=1
				Az=Bo+56;Bm+=1
	if Bm!=8:r+=1
	AR=0
	for A_ in(8,16):
		for AS in(35,42,48,50):
			D3=1<<AS;AT=4000;B0=AT<<17|15;Bp=Ae((P.randint(1,5000),P.randrange(A_))for A in A(200));D4=[A<<17|B for(A,B)in Bp]
			for B1 in(1,-1):
				B2={};B3={};Bq=1<<55 if B1>0 else(1<<55)+(A_-1)*D3
				for B4 in D4:
					if B4>B0:break
					A1=B4&15;D5=Bq+(A1<<AS)if B1>0 else Bq-(A1<<AS);A2=D5+(B4>>16);B2[A2]=B2.get(A2,0)+720&65535
				for(Z,A1)in Bp:
					if Z>AT:break
					D6=A1 if B1>0 else A_-1-A1;A2=(1<<55)+(D6<<AS)+(Z<<1);B3[A2]=B3.get(A2,0)+720&65535
				if B2!=B3:AR+=1
			if AT<<17|15>B0 or AT+1<<17|0<=B0:AR+=1
	B5=0
	for Br in(-64,-63,-1,0,1,63,64,559):
		Bs=Br>>6
		for Bt in(8,16,32,64):
			Bu=R(I(log2(Bt)));Bv=Br>>Bu<<Bu;D7=Bv+Bt-1
			if Bv>>6!=Bs or D7>>6!=Bs:B5+=1
	import fd_bounds as D8;AU=D8.main();import exact_levels as D9;Bw=D9.main();B6=AU['eps_or_bound'];A3=0
	if not B6<=M.SC_GUARD_DELTA:A3+=1
	import stor_bound as AV;A4=AV.main()
	if not(A4[o]and AU[o]and B6<=AH(AV.EPS_OR_MAX)and AH(AV.EPS_OR_MAX)<=AH(AV.DELTA)and AU['exact_per_orbit_ir_log2']<=log2(M.C_LAT_EXC)and Bw[o]):A3+=1
	Bx=i(A4['sink_ok']);By=Bz=Y;B_=551.94
	for DA in A(120):
		C0=((DA+.5)/12e1)**.4;C1=sqrt(J-C0)*B_
		for DB in A(8):
			B7=8.*(DB+.5)/8.;C2={}
			for y in A(ceil(B7-C1),R(B7+C1)+1):W=X(Y,J-C0-((y-B7)/B_)**2)**3;C2.setdefault(y>>3,[]).append(W)
			for C3 in C2.values():By+=8.*X(C3);Bz+=E(C3)
	C4=By/Bz
	if not C4<=1.05:A3+=1
	B8=0;B9=256;DC=[32768-P.randint(2000,8000)for A in A(B9)];b=[DC[:]for A in A(8)];C5=k()
	for Q in A(8):
		for AW in A(B9):
			if P.random()<.03:b[Q][AW]=b[Q][AW]+9000&65535
			if b[Q][AW]&32768:C5.add((Q,AW))
	C6=k()
	for U in A(0,B9,4):
		C7=0
		for Q in A(8):DD=b[Q][U]|b[Q][U+1]<<16|b[Q][U+2]<<32|b[Q][U+3]<<48;C7|=DD
		if C7&0x8000800080008000:
			for Q in A(8):
				for C8 in A(4):
					if b[Q][U+C8]&32768:C6.add((Q,U+C8))
	if C6!=C5:B8+=1
	from fractions import Fraction as A5;DE=[A5(A)for A in M.H_COEFFS];BA=[[A5(A,3)for A in A]for A in M.ZK_NUM];B=L.PHI_F3
	def DF(a,b):
		B=[A5(0)]*(C(a)+C(b)-1)
		for(F,G)in c(a):
			for(H,I)in c(b):B[F+H]+=G*I
		while C(B)>6:
			D=B.pop()
			if D:
				J=C(B)-6
				for E in A(6):B[J+E]-=D*DE[E]
		return B+[A5(0)]*(6-C(B))
	K=[BA[B][:]+[A5(1 if B==A else 0)for A in A(6)]for B in A(6)]
	for S in A(6):
		C9=next(A for A in A(S,6)if K[A][S]!=0);K[S],K[C9]=K[C9],K[S];DG=K[S][S];K[S]=[A/DG for A in K[S]]
		for A8 in A(6):
			if A8!=S and K[A8][S]:DH=K[A8][S];K[A8]=[K[A8][A]-DH*K[S][A]for A in A(12)]
	DI=[A[6:]for A in K];AX=0
	for d in A(6):
		for e in A(6):
			DJ=DF(BA[d],BA[e]);CA=[E(DJ[A]*DI[A][B]for A in A(6))for B in A(6)]
			if A7(A.denominator!=1 for A in CA):AX+=1
			else:
				DK=[A.numerator for A in CA]
				for BB in A(3):
					if E(B[BB][A]*DK[A]for A in A(6))%3!=B[BB][d]*B[BB][e]%3:AX+=1
	CB=(B[0][0]*(B[1][1]*B[2][2]-B[1][2]*B[2][1])-B[0][1]*(B[1][0]*B[2][2]-B[1][2]*B[2][0])+B[0][2]*(B[1][0]*B[2][1]-B[1][1]*B[2][0]))%3;DL=CB!=0 and j(B[A][0]==1 for A in A(3));BC=[B.index(t(E(B[C][A]*V[A][D]for A in A(6))%3 for D in A(6)))for C in A(3)];DM=Ae(BC)==[0,1,2]and BC!=[0,1,2];CC=E(1 for B in A(729)if A7(B//3**A%3==0 and B//3**(3+A)%3==0 for A in A(3)));CD=E(1<<3-E(1 for A in A(3)if B//3**A%3==0)for B in A(27));BD=0;CE=0
	for T in A(250):
		BE=[P.randint(-40,40)for A in A(6)];BF=[P.randint(-40,40)for A in A(6)]
		if not A7(BE)or not A7(BF):continue
		if L._bad_f3(BE+BF):
			CE+=1
			if M.is_ideal_primitive_oh(BE,BF):BD+=1
	BG=0;AY=[G]*448
	for A9 in A(1,7):
		for AA in A(1,61):
			BH=A9<<6|AA;f=[A for A in A(AA)if not A9>>A%3&1]
			if not f:AY[BH]='NONE',0,0
			elif C(f)==1:AY[BH]='TAIL1',f[0],1
			else:CF=[f[A+1]-f[A]for A in A(C(f)-1)];AB='C3'if j(A==3 for A in CF)else'C12'if CF[-1]==1 else'C21';AY[BH]=AB,f[0],C(f)
	AZ=[(0,2880),(3840,3864)]+[(8192*A,8192*A+5554)for A in A(1,12)]+[(131072,139264)];AZ.sort();CG=E(1 for A in A(C(AZ)-1)if AZ[A][1]>AZ[A+1][0])
	for A9 in A(1,7):
		for CH in h(A(0,64))+[120,121,125]:
			Aa=[];CI,CJ,AC=1000,2000,CH
			while AC>0:
				AA=60 if AC>60 else AC;AB,CK,e=AY[A9<<6|AA]
				if e>0:
					AD,AE=CI+CK*7,CJ+CK*13
					if AB=='TAIL1':Aa.append((AD,AE))
					elif AB=='C3':
						for d in A(e):
							Aa.append((AD,AE))
							if d+1<e:AD+=21;AE+=39
					else:
						BI=1 if AB=='C12'else 2;AF=[]
						for T in A(e-1):AF.append(BI);BI=3-BI
						AF.reverse()
						for d in A(e):
							Aa.append((AD,AE))
							if d<C(AF):AD+=AF[d]*7;AE+=AF[d]*13
				AC-=AA
				if AC>0:CI+=420;CJ+=780
			w=[(1000+A*7,2000+A*13)for A in A(CH)if not A9>>A%3&1]
			if Aa!=w:BG+=1
	AG=0
	for CL in(-3145728,-100000,-17,-1,0,1,2,3,17,100000,3145728):
		z=CL+(768<<12)&4294967295;DN=z*1431655766>>32;DO=z-3*DN
		if DO!=CL%3:AG+=1
	for CM in(0,1,2,50,400):
		Ab=2369;s=CM<<12|Ab;CN=0
		while O:
			if s&4095!=Ab:AG+=1
			p=2048+((Ab-2048)*5+7)%729;s=s&~4095|p;s=s-4096&F;Ab=p;CN+=1
			if s>>63&1:break
		if CN!=CM+1:AG+=1
	Ac=0;BJ=ceil(2.**A4['score_node_log2']/2.**38);CO=R(2.**A4['Ea_plus_log2'])+1
	if not(BJ<1<<26 and(BJ-1<<38)+CO+1<1<<64):Ac+=1
	for CP in(0,1,(1<<34)-1,(1<<35)-1):
		for CQ in(0,1,BJ-1):
			for CR in(1,CO):
				CS=CP<<29|CQ
				if CS>>26!=8*CP or CR+(CS<<38&F)&F!=(CQ<<38)+CR:Ac+=1
	CT=AX==0 and DL and DM and CC==217 and CD==125 and BD==0 and CE>=40 and BG==0 and CG==0 and AG==0 and Ac==0;DP=CT and CY and Ca and CZ==0 and AJ==0 and Ai==0 and Ah==3072 and Ba and x==0 and An>=300 and At==0 and AN<25. and r==0 and AR==0 and B5==0 and A3==0 and Bx and B8==0;return l(ok=DP,b1_cov_k64_exact=I(BN,5),b1_cov_k256_exact=I(Af,5),b1_pref_cov_budget=M.B1_PREF_COV,b1_c_hit_lo_exact=I(BP,6),b1_c_hit_lo_budget=M.C_HIT_LO,b1_c_b1_row_budget=M.C_B1_ROW,b1_e2e=u,b1c_e2e=Ag,lat_apply_e2e=BO,a0_chord_kta_tested=Ah,a0_chord_kta_errs=AJ,a0_chord_ai_order_errs=Ai,a0_chord_mean_points=I(BX,2),a0_chord_mean_pieces=I(BY,4),a0_chord_piece_mean_points=I(BZ,2),cone3_s35_alg_ok=Ba,cone3_bijection_tested=An,cone3_bijection_errs=x,fd_rem0_max_r2_bits=I(AN,2),fd_rem0_u40_errs=At,tbnz14_single_slot_errs=r,sh17_x4_var_ks_errs=AR,b0_floor_div_nest_errs=B5,over_radius_eps_bound=I(B6,7),fd_bounds=AU,exact_levels=Bw,scan_group_overhead=I(C4,4),stor_bound=A4,fd_A1_min_log2=I(log2(Au),2),row_capacity_guard_errs=A3,dummy_sink_blocks_c0=1<<15,dummy_sink_disjoint_ok=Bx,init_scan8_readonly_errs=B8,v28_wheel_ok=CT,v28_wheel_hom_errs=AX,v28_wheel_det3_f3=CB,v28_wheel_sigma_perm=BC,v28_wheel_bad_729=CC,v28_wheel_rep_27=CD,v28_wheel_false_discards=BD,v28_wheel_wtab_errs=BG,v28_sp_alias_errs=CG,v28_wheel_x23_barrett_errs=AG,v28_emit10_errs=Ac)
D=re.compile;B='x(\\d+)';H='#(\\d+)';BL=[(e,D(rf"ldp {B}, {B}, \[{B}\], {H}$")),(f,D(rf"ldp {B}, {B}, \[{B}\]$")),(m,D(rf"stp {B}, {B}, \[{B}\], {H}$")),(Ah,D(rf"stp {B}, {B}, \[{B}, #-(\d+)\]!$")),(Ag,D(rf"str {B}, \[{B}, #-(\d+)\]!$")),('ld64b',D(rf"ld64b {B}, \[{B}\]$")),('st64b',D(rf"st64b {B}, \[{B}\]$")),(BF,D(rf"stp {B}, {B}, \[{B}\]$")),(r,D(rf"ldr {B}, \[{B}\], {H}$")),(s,D(rf"ldr {B}, \[{B}, {B}\]$")),(u,D(rf"str {B}, \[{B}\], {H}$")),(BE,D(f"add {B}, {B}, {B}, lsl {H}$")),(BD,D(f"add {B}, {B}, {B}$")),(p,D(f"add {B}, {B}, {H}, lsl #12$")),(x,D(f"add {B}, {B}, {H}$")),(BC,D(f"sub {B}, {B}, {B}, lsl {H}$")),(BB,D(f"sub {B}, {B}, {H}$")),(Af,D(f"sub {B}, xzr, {B}$")),(B9,D(f"sub {B}, {B}, {B}$")),(V,D(f"subs {B}, {B}, {B}$")),(Q,D(f"subs {B}, {B}, {H}$")),(P,D(f"cmp {B}, {H}$")),('cmp',D(f"cmp {B}, {B}$")),('tst',D(f"tst {B}, {B}$")),('orr',D(f"orr {B}, {B}, {B}$")),(B8,D(f"csel {B}, {B}, {B}, hs$")),(Ac,D(f"csel {B}, {B}, {B}, hi$")),(AC,D(f"and {B}, {B}, #0x([0-9a-f]+)$")),(AZ,D(f"and {B}, {B}, {H}$")),('lsr',D(f"lsr {B}, {B}, {H}$")),('ubfx',D(f"ubfx {B}, {B}, {H}, {H}$")),(AB,D(f"adr {B}, ([.\\w]+)$")),('blr',D(f"blr {B}$")),('br',D(f"br {B}$")),(AA,D('b ([.\\w]+)$')),(B1,D('ret(?: x\\d+)?$')),(A5,D(f"cbz {B}, ([.\\w]+)$")),(Z,D(f"tbz {B}, {H}, ([.\\w]+)$")),(a,D(f"tbnz {B}, {H}, ([.\\w]+)$")),(b,D('b\\.(eq|ne|hi|lo|ls|hs|pl) ([.\\w]+)$')),(B7,D(rf"staddh w(\d+), \[{B}\]$")),(B6,D(rf"staddb w(\d+), \[{B}\]$")),(B5,D(rf"ldp {B}, {B}, \[sp, {H}\]$")),(B4,D(rf"stp {B}, {B}, \[sp, {H}\]$")),(B3,D(rf"ldp {B}, {B}, \[{B}, {H}\]$")),(As,D(rf"ldr {B}, \[{B}, {H}\]$")),('ldr',D(rf"ldr {B}, \[{B}\]$")),(Ar,D(rf"ldr {B}, \[{B}, {B}, lsl #3\]$")),(Aq,D(rf"ldr {B}, \[sp, {H}\]$")),(Ap,D(rf"str {B}, \[sp, {H}\]$")),(AY,D(rf"str {B}, \[{B}, {H}\]$")),(AO,D(rf"str {B}, \[{B}, #-(\d+)\]$")),(AN,D(rf"ldur {B}, \[{B}, #-(\d+)\]$")),(AX,D(rf"str xzr, \[{B}, {H}\]$")),('str',D(rf"str {B}, \[{B}\]$")),(AM,D(rf"str {B}, \[{B}, {B}, lsl #3\]$")),('ldar',D(rf"ldar {B}, \[{B}\]$")),('bl',D('^bl ([.\\w]+)$')),(AJ,D(f"^mrs {B}, nzcv$")),(_k,D(f"^msr nzcv, {B}$")),(AI,D(f"sub sp, sp, {H}$")),(AG,D(f"add sp, sp, {H}$")),(_n,D(rf"stp {B}, {B}, \[sp, #-(\d+)\]!$")),(AF,D(rf"ldp {B}, {B}, \[sp\], {H}$")),(A3,D(f"cbnz {B}, ([.\\w]+)$")),(_p,D(f"add {B}, sp, {H}$")),('ldadd',D(rf"ldadd {B}, {B}, \[{B}\]$")),(Ao,D(f"add {B}, {B}, {B}, lsr {H}$")),(An,D(f"sub {B}, {B}, {H}, lsl #12$")),(Al,D(f"mov {B}, {H}$")),(AW,D(f"mov {B}, {B}$")),('extr',D(f"extr {B}, {B}, {B}, {H}$")),('sbfx',D(f"sbfx {B}, {B}, {H}, {H}$")),('mul',D(f"mul {B}, {B}, {B}$")),('madd',D(f"madd {B}, {B}, {B}, {B}$")),('msub',D(f"msub {B}, {B}, {B}, {B}$")),('udiv',D(f"udiv {B}, {B}, {B}$")),(Ak,D(f"lsl {B}, {B}, {B}$")),('bfi_w',D('bfi w(\\d+), w(\\d+), #(\\d+), #(\\d+)$')),(Aj,D(rf"ldr {B}, \[{B}, w(\d+), sxtw #3\]$")),(Ai,D(rf"ldr {B}, \[{B}, w(\d+), uxtw #3\]$"))]
def y(path,prefix):
	D,J,F,B,E,H=[],{},[],G,G,[]
	for K in AL.ko(path):
		I=K.strip()
		if I.startswith(CN):B=I.split()[1];continue
		if I.startswith(CM):B=G;continue
		A=K.split('//',1)[0].strip()
		if B is G or not B.startswith(prefix)or not A:continue
		if A.startswith('.rept'):E,H=R(A.split()[1]),[];continue
		if A.startswith('.endr'):
			for L in H*E:D.append(L);F.append(B)
			E=G;continue
		if A.endswith(w):J[A[:-1]]=C(D);continue
		if A.startswith('.'):continue
		if E is not G:H.append(A)
		else:D.append(A);F.append(B)
	return D,J,F
def BM(path):return y(path,'b1_')
def lat_apply_e2e(path,seed=20261125):
	CS='e8_sync_apply';BO='emit8_lazy_flush';Af=_B;B3='emit8_epoch_flush';AP=_C;b=path;BY,Ag,Df=y(b,'lat_');CT=q(BY,Ag);CU=L.count_kernel_segments(b);BZ=CU.get(AK,-1);B4=E(1 for A in Df if A=='lat_apply_page');AQ=Ag['apply_end']-Ag['apply'];CV=CU.get(_D,-1);CW=(BZ-3+2)/4089.;CX=(AQ+2)/(AQ//10*8)+(B4+8+CV)/4089.;Ba=random.Random(seed);Dg,Ee,r=y(b,'emit');Ef=[A for A in Dg];A3,d,Ah,s,Bb={},{},G,G,G;t={AE:[],A_:[],Az:[],Au:[]};B5=G
	for CY in AL.ko(b):
		Bc=CY.strip()
		if Bc.startswith(CN):Ah=Bc.split()[1];continue
		if Bc.startswith(CM):Ah=G;continue
		D=CY.split('//',1)[0].strip()
		if not D or D.startswith('.')and not D.endswith(w):continue
		if D.endswith(w):
			if s is not G and s!=Ab:d.setdefault(s,[]).append(D)
			if s!=Ab:s=D[:-1]if D[:-1]in(CL,BW,BV,BU,Ay,CK,Ab)else G
			B5=D[:-1]if D[:-1]in t else G
			if D in(CJ,CI)and Bb in(BT,CH):d[Bb]=D
			continue
		if s is not G:
			d.setdefault(s,[]).append(D)
			if s not in(Ay,CK,Ab)or C(d[s])>=2:s=G
		if Ah:A3.setdefault(Ah,[]).append(D);Bb=Ah
		if B5:
			t[B5].append(D)
			if D.startswith('b '):B5=G
	B6=d.get(Ab,[]);Dh=d.get(CL)==['wheel_disp4:']and d.get(BT)==CJ and d.get(CH)==CI and d.get(BW)==['add x2, x2, x26']and d.get(BV)==['add x2, x2, x26, lsl #1']and d.get(BU)==['add x2, x2, x16']and d.get(Ay)==[BS,Ax]and B6==[BS,Ax]and B1 not in B6;AR=A3.get(CG,[]);Bd=A3.get(BT,[]);B7=A3.get(CC,[]);Be=A3.get('emit9_step2',[]);Bf=A3.get('emit9_step3',[]);Bg=A3.get(CB,[]);Di=A3.get(AK,[]);Dj=[BS,Ax];CZ=AR+Bd+B7+Be+Bf+Bg+Dj;Ca=C(AR);Bh=Ca+C(Bd);Cb=Bh+C(B7);Cc=Cb+C(Be);Dk=Cc+C(Bf);Dl=Dk+C(Bg);Cd=C(CZ);Ce=Cd+C(t[AE]);Cf=Ce+C(t[A_]);Cg=Cf+C(t[Az]);Ch=Cg+C(t[Au]);Ci=CZ+t[AE]+t[A_]+t[Az]+t[Au]+Di;Dm,Dn,_=y(b,_D);Bi=C(Ci);Cj=Ci+Dm;B8=C(Cj);Bj=B8+1;Ck={BW:Bh+4,BV:Cb+4,BU:Cc+4,Ay:Dl,AE:Cd,A_:Ce,Az:Cf,Au:Cg,AK:Ch,BP:Ch+13,BR:B8,BQ:Bj};Ck.update({A:Bi+B for(A,B)in Dn.items()});Cl=q(Cj,Ck);J={};e=1<<48;Ai=1<<50;u=1<<46;A4=1<<45;AS=A4+(1<<20);Bk=19;Bl=u+1024;Aj=u+2048;J[u+400]=Bl;J[Bl]=(1<<54)+1048576;J[Bl+8]=Aj;J[u+480]=Bk;J[u+488]=0xcafebabe12345678;AT=0,1,3,6;Ak={A:(1<<54)+65536*(A+1)for A in AT};Cm={A:{}for A in AT};Bm={A:{}for A in AT}
	for AA in AT:J[e+8*AA]=Ak[AA]+64;J[Ak[AA]]=e+8*AA;J[Ak[AA]+24]=AA;J[Aj+8*AA]=0
	Bn=4294967291&~(7<<23)|1<<23;Do=Bn-(1<<32)if Bn>>31 else Bn;J[A4+(Do<<3)&F]=AS;J[AS+48]=4*Bh;J[AS+56]=4*Ca;Bo=0;Dp=0;T=O
	try:
		B9=W(Cl,J,G);K=B9.x;K[1]=8;K[10]=A4;K[16]=24;K[17]=24;K[26]=8;K[27]=8;K[31]=u;Cn=1<<48;Dq=0,1,3,6;Al=8178
		for x in A(Al):
			for Am in Dq:Co=1+(x*37+Am*13)%4096 if x<4089 else 5001+(x*53+Am*17)%4096;J[Ai+8*(x*7+Am)]=Cn+Co;AU=Cn+Co;Bm[Am][AU]=Bm[Am].get(AU,0)+Bk&255
		Bp={};K[23]=Al-1;Cp=O
		for x in A(Al):
			K[10]=A4;K[2]=e-(8 if x==0 else 0);K[5]=Ai+8*(x*7-(1 if x==0 else 0));K[6]=4294967291;K[14]=1;K[0]=7 if x==0 else 6;K[23]=K[23]-1&F;B9.N=i(K[23]>>63);Dr=B9.run(0,{B8,Bj},{},Bp)
			if Dr!=(Bj if x==Al-1 else B8)or B9.N!=i(K[23]>>63):Cp=N
		Bq,Ds,_=y(b,_A);Dt,Du,_=y(b,_E);AV=l(Ds);AV.update({A:C(Bq)+B for(A,B)in Ag.items()});Dv=C(Bq)+C(BY);AV.update({A:Dv+B for(A,B)in Du.items()});Dw=q(Bq+BY+Dt,AV);Cq=0
		for An in AT:
			Br=J[Aj+8*An]
			while Br:Bo+=1;Br=J[Br+32]
			A5=W(Dw,J,Cm[An]);A5.x[22]=Aj+8*An;A5.x[24]=e+8*An;A5.x[25]=Ak[An]+64;A5.x[21]=Bk;A5.x[26]=4*AV[Af];A5.x[27]=4*AV[AP];A5.x[31]=u;Cr={};A5.run(AV[_A],k(),{},Cr);Cq+=E(Cr.values())
		Dx=E(B for(A,B)in Bp.items()if A<Bi);Cs=E(B for(A,B)in Bp.items()if A>=Bi);Dy=Cp and j(J[e+8*A]==Ak[A]+64 and J[Aj+8*A]==0 and Cm[A]==Bm[A]for A in AT);T=Dh and C(AR)==4 and C(Bd)==2 and C(B7)==6 and C(Be)==6 and C(Bf)==6 and C(Bg)==4 and Bo==8 and Dp==0 and Dx==Al*27+2+1+120 and Cs==136 and Cs+Cq<=8*int(5184.852)and Dy and K[1]==8 and K[31]==u and J[u+488]==0xcafebabe12345678 and j(A[0]!=Aa for A in Cl)
		if T:
			Dz=[A.split('//',1)[0].strip()for A in AL.ko(b)];BA,Ct,Bs,BB={},[],N,G
			for D in Dz:
				if not D:continue
				if D=='.altmacro':Bs=O;continue
				if D=='.noaltmacro':Bs=N;continue
				if not Bs:continue
				if D.startswith('.macro '):Bt=D[7:].strip().split(G,1);Cu=Bt[0];D_=[A.strip()for A in Bt[1].split(',')]if C(Bt)>1 else[];BB=Cu;BA[Cu]=D_,[];continue
				if D=='.endm':BB=G;continue
				if BB is not G:BA[BB][1].append(D)
				else:Ct.append(D)
			AB={};f=[];A0={};Cv={};Bu={};E0={'__builtins__':{}}
			def Bv(expr):
				A=expr
				if A in AB:return AB[A]
				if A.isdigit():return R(A)
				B=Cv.get(A)
				if B is G:B=compile(A,'','eval');Cv[A]=B
				return R(DW(B,E0,AB))
			def Cw(ln,env):
				if not env or'\\'not in ln:return ln
				A=ln
				for(B,C)in env.items():A=A.replace(rf"\{B}\()",g(C)).replace(f"\\{B}",g(C))
				return A
			def BC(lines,env):
				P='.if ';J=env;L=lines;E,M=0,C(L)
				while E<M:
					B=L[E];E+=1
					if J and'\\'in B:B=Cw(B,J)
					if not B:continue
					if B.startswith('.set '):R,S=B[5:].split(',',1);AB[R.strip()]=Bv(S.strip());continue
					if B.startswith(P):
						H=[(B[4:].strip(),[])];F=0
						while E<M:
							D=L[E];E+=1
							if D.startswith(P):F+=1;H[-1][1].append(D)
							elif D=='.endif':
								if F==0:break
								F-=1;H[-1][1].append(D)
							elif F==0 and D.startswith('.elseif '):H.append((D[8:].strip(),[]))
							elif F==0 and D=='.else':H.append(('1',[]))
							else:H[-1][1].append(D)
						for(T,I)in H:
							if Bv(Cw(T,J)):BC(I,J);break
						continue
					if B.startswith(CF):
						U=Bv(B[6:].strip());I=[];F=0
						while E<M:
							D=L[E];E+=1
							if D.startswith(CF):F+=1;I.append(D)
							elif D=='.endr':
								if F==0:break
								F-=1;I.append(D)
							else:I.append(D)
						for c in A(U):BC(I,J)
						continue
					if w in B and not B.startswith('.'):
						N,V=B.split(w,1)
						if N.strip()and' 'not in N.strip():
							A0[N.strip()]=C(f);B=V.strip()
							if not B:continue
					elif B.endswith(w):A0[B[:-1].strip()]=C(f);continue
					K=B.split(G,1)
					if K[0]in BA:
						W,X=BA[K[0]];Y=[A.strip()for A in(K[1].split(',')if C(K)>1 else[])];Q={B:g(AB[A[1:]])if A.startswith('%')else A for(B,A)in v(W,Y)};O=K[0],BX(Q.items())
						if O in Bu:f.extend(Bu[O]);continue
						Z,a,b=C(f),C(A0),dict(AB);BC(X,Q)
						if C(A0)==a and AB==b:Bu[O]=f[Z:]
						continue
					f.append(B)
			BC(Ct,{})
			def BD(start_idx):
				B=[]
				for D in A(start_idx,C(f)):
					B.append(f[D])
					if f[D]==Ax:break
				return B
			P={};AC=(1<<54)+8
			for BE in A(790):P[e+8*BE]=AC+56+65536*BE;P[Ai+8*BE]=(1<<48)+BE+1
			def Cx(mode,s_op,bm,r0,Lc):
				E=mode;B=[A for A in A(Lc)if not bm>>(r0+A)%3&1]
				if not B:return B,h(B6)
				if C(B)==1:
					D=B[0]
					if D==0:return B,BD(A0[f"e{E}_s0_p0"]+127*s_op)
					return B,BD(A0[f"wheel_skip{D}_emit{E}_last"])
				D=B[0];H=[B-A for(A,B)in v(B,B[1:])];G=bin(bm).count('1');F=0 if G==0 else 3 if G==2 else 1 if H[-1]==1 else 2
				if D==0:I=128 if F==0 else 43 if F==3 else 86;return B,BD(A0[f"e{E}_s0_p{F}"]+(I-C(B))*s_op)
				return B,BD(A0[f"e{E}_s{D}_p{F}_k{C(B)}"])
			for(BF,Ao,Bw)in((8,5,3),(9,6,4)):
				for Y in(0,1,3,7):
					for A8 in(0,1):
						for V in(1,2,3,12,128):
							n,Cy=Cx(BF,Ao,Y,A8,V);Cz=h(AR)+Cy;E1=C(AR);Z=C(Cz);Ap={BR:Z,BQ:Z+1}
							for AD in Cy:
								if AD.startswith('tbnz ')and CE in AD:Ap[AD.rsplit(',',1)[1].strip()]=Z+2
							E2=q(Cz,Ap);AF=A8&4294967295&~(7<<23)|Y<<23;Bx=AF-(1<<32)if AF>>31 else AF;P[A4+(Bx<<3)&F]=AS;P[AS+(V-1)*8]=4*E1;P.update({e+8*A:AC+56+65536*A for A in A(V)});AW=W(E2,P,{});B=AW.x;B[1],B[2],B[5],B[6],B[0],B[14]=8,e,Ai,A8,V-1,Y;B[10],B[16],B[17],B[23],B[26],B[27]=A4,24,24,1,8,8;Aq={};AW.run(0,{Z,Z+1},{},Aq);By=[P[AC+56+65536*A]-(1<<48)-1 for A in A(V)if P[e+8*A]==AC+64+65536*A];E3=4+(2 if n and n[0]>0 else 0)+(Ao*(C(n)-1)+Bw if n else 0)+1
							if By!=n or E(Aq.values())!=E3:T=N;break
						if not T:break
					if not T:break
				if not T:break
			if T:
				E4,E5,r=y(b,'chord_chunk')
				def E6(start_idx):
					B=[]
					for D in A(start_idx,C(f)):
						B.append(f[D])
						if f[D]==B1:break
					return B
				C_=(0,0,128),(0,1,86),(0,1,85),(1,2,85),(0,3,43),(1,3,43),(2,3,42);D0=[AS+8192*(A+1)for A in A(3)]
				for(BF,Ao,Bw)in((8,5,3),(9,6,4)):
					E7={A:E6(A0[f"c{BF}_s{A[0]}_p{A[1]}_k{A[2]}"])for A in C_}
					for Y in(0,1,3,7):
						for A8 in(-5,-4):
							for V in(129,256,781):
								n=[A for A in A(V)if not Y>>(A8+A)%3&1];BG=(V+127)//128;D1=V-128*(BG-1);E8=(A8+128*(BG-1))%3;r,E9=Cx(BF,Ao,Y,E8,D1);o=h(AR);D2=C(o);o.extend(E4);EA=C(o);o.extend(B6);EB=C(o);o.extend(E9);D3={}
								for D4 in C_:D3[D4]=C(o);o.extend(E7[D4])
								Z=C(o);Ap={CG:0,CD:D2+E5[CD],BR:Z,BQ:Z+1}
								for AD in o:
									if AD.startswith('tbnz ')and CE in AD:Ap[AD.rsplit(',',1)[1].strip()]=Z+2
								EC=q(o,Ap)
								for D5 in A(3):
									Bz=D0[D5];P[Bz+(V-1)*8]=4*(EA if Y==7 else D2);P[Bz+(D1-1)*8]=4*EB
									if Y<7:BH=[A for A in A(128)if not Y>>(D5+A)%3&1];ED=BH[0];EE=BH[-1]-BH[-2];D6=bin(Y).count('1');EF=0 if D6==0 else 3 if D6==2 else 1 if EE==1 else 2;P[Bz+6248]=4*D3[ED,EF,C(BH)]
								for EG in A(BG):D7=A8+128*EG;AF=D7&4294967295&~(7<<23)|Y<<23;Bx=AF-(1<<32)if AF>>31 else AF;P[A4+(Bx<<3)&F]=D0[D7%3]
								P.update({e+8*A:AC+56+65536*A for A in A(V)});AW=W(EC,P,{});B=AW.x;B_=0 if V==781 else F;AW.N=i(B_>>63);B[1],B[2],B[5],B[6],B[0],B[14]=8,e,Ai,A8&4294967295,V-1,Y;B[10],B[16],B[17],B[23],B[26],B[27]=A4,24,24,B_,8,8;B[30],B[31]=0xcafebabe12345678,u;Aq={};EH=AW.run(0,{Z,Z+1},{},Aq);By=[P[AC+56+65536*A]-(1<<48)-1 for A in A(V)if P[e+8*A]==AC+64+65536*A];D8=2 if n and n[0]>0 else 0;EI=8 if Y==7 else 7+D8+(BG-1)*(6+D8+21)+(Ao*(C(n)-1)+Bw if n else 0)+2;EJ=Z if B_==0 else Z+1
								if By!=n or B[30]!=0xcafebabe12345678 or EH!=EJ or E(Aq.values())>EI:T=N;break
							if not T:break
						if not T:break
					if not T:break
	except(Aw,S,Av):T=N
	BI,D9,C0={},{},{};EK=1<<44;DA={};AG=T
	try:
		for(C1,DB,EL)in((4089,19,8),(4089,13,72),(4089,11,136),(257,17,8),(64,9,72),(1,15,8),(0,7,8)):
			Ar=EK+EL;BI[Ar]=C1;BI[Ar+8]=DB
			for EM in A(C1):AU=(1<<40)+Ba.randrange(1,512);BI[Ar+56+8*EM]=AU;C0[AU]=C0.get(AU,0)+DB&255
			C2=W(CT,BI,D9);C2.x[28]=Ar;C2.run(Ag[DV],k(),{},DA)
			if C2.x[4]!=Ar+56+8*C1:AG=N
		AG=AG and D9==C0
	except(Aw,S,Av):AG=N
	DC=E(DA.values());DD=12589;DE=DD*(AQ+2)/(AQ//10*8)+7*(B4+34);C3,U,r=y(b,B3);DF,EN,r=y(b,_E);U=l(U)
	for(EO,C4)in EN.items():U[EO]=C(C3)+C4
	DG=q(C3+DF,U);AH,DH={},{};z,H,A1,BJ=1<<40,1<<54,(0,0,1,7,8,9,63,64,65,1024,1027,2048,4095,8184,0),17;DI=[{}for A in A(C(A1))];C5=[{}for A in A(C(A1))]
	for(Q,As)in c(A1):
		AI=H+Q*65536;At=AI+64;A2=z+8*(37*Q+5);AH[AI]=A2;AH[AI+24]=Q;AH[A2]=At+8*As
		for C6 in A(As):AJ=(1<<48)+Ba.randrange(1,2048);AH[At+8*C6]=AJ;C5[Q][AJ]=C5[Q].get(AJ,0)+BJ&255
	B0=0
	def EP(u):
		nonlocal B0;B0+=1;A=u.x[14]
		if A<0 or A>=C(A1)or u.x[23]!=H+A*65536+64:raise S('bad e8 node')
		u.x[28]=u.x[23];u.m16=DI[A]
	def DJ(u):u.m16={}
	AM=W(DG,AH,{});AM.x[21]=BJ;AM.x[23]=H+64;AM.x[24]=65536;AM.x[25]=H+64+65536*C(A1);AM.x[26]=4*U[Af];AM.x[27]=4*U[AP];AM.run(U[B3],k(),{U[CS]:EP,U[AP]:DJ},DH);BK=DI==C5 and B0==E(1 for A in A1 if A>0)and E(DH.values())+16*B0<=C(A1)*7.+B0*38.5+E(A1)*1.251+3. and j(AH[H+A*65536]==z+8*(37*A+5)and AH[z+8*(37*A+5)]==H+A*65536+64 for A in A(C(A1)));EQ,DK={H:z,z:H+64,H+65536:z+40,z+40:H+65536+64},{};AX=W(DG,EQ,{});AX.x[23]=H+64;AX.x[24]=65536;AX.x[25]=H+64+131072;AX.x[26]=4*U[Af];AX.x[27]=4*U[AP];AX.run(U[B3],k(),{},DK);DL=(E(DK.values())-3)/2.;C7=U[Af]-U['e8_apply'];DM=(C7+2)/(C7//10*8);DN,p,r=y(b,BO);p=l(p);p.update({A:C(DN)+B for(A,B)in U.items()});DO=q(DN+C3+DF,p);a=0,1,2040,7,8,63,4095,64,0,9,1024,2041,2039,0,5,17,8183,12,2040;AN,C8={},{};C9=[{}for A in a];BL=[{}for A in a];AY=5242880
	for(Q,As)in c(a):
		AI=H+Q*65536;At=AI+64;A2=z+8*(37*Q+5);AN[AI]=A2;AN[AI+24]=Q;AN[A2]=At+8*As;AN[AY+8*Q]=A2
		for C6 in A(As):AJ=(1<<48)+Ba.randrange(1,2048);AN[At+8*C6]=AJ;BL[Q][AJ]=BL[Q].get(AJ,0)+BJ&255
	CA=[0]
	def ER(u):
		CA[0]+=1;A=u.x[14]
		if A<0 or A>=C(a)or u.x[23]!=H+A*65536+64:raise S('e8l')
		u.x[28]=u.x[23];u.m16=C9[A]
	X=W(DO,AN,{});X.x[15]=49152;X.x[19]=H+64+65536*C(a);X.x[21]=BJ;X.x[22]=AY;X.x[23]=H+64;X.x[24]=65536;X.x[25]=AY+8*(C(a)&~7);X.x[26]=4*p[Af];X.x[27]=4*p[AP];X.x[31]=9437184;DP={p[CS]:ER,p[AP]:DJ};X.run(p[BO],k(),DP,C8);CO=CA[0];ES=E(A for A in a if A>=2040);ET=E(C8.values())+16*CO;EU=j(C9[A]==(BL[A]if B>=2040 else{})for(A,B)in c(a))and ET<=2.75*C(a)+98.*CO+1.251*ES+16;CP,DQ={},{}
	for Q in A(16):A2=z+8*(37*Q+5);CP[AY+8*Q]=A2;CP[A2]=H+Q*65536+64+800
	AO=W(DO,CP,{});AO.x[15]=49152;AO.x[19]=H+64+1048576;AO.x[22]=AY;AO.x[23]=H+64;AO.x[24]=65536;AO.x[25]=AY+128;AO.run(p[BO],k(),{},DQ);EV=(E(DQ.values())-8)/16.;EW=EU and CO==E(A>=2040 for A in a)and EV<=2.75 and j(AN[z+8*(37*A+5)]==H+A*65536+64+(0 if B>=2040 else 8*B)for(A,B)in c(a));X.x[23]=H+64;X.x[25]=H+64+65536*C(a);X.run(p[B3],k(),DP,C8);BK=BK and EW and C9==BL and CA[0]==E(A>0 for A in a);AZ=O;DR=L._E8_G;Ac=[[.0]*6 for A in A(6)]
	for A9 in A(6):
		for BM in A(A9,6):DS=DR[A9][BM]-E(Ac[A][A9]*Ac[A][BM]for A in A(A9));Ac[A9][BM]=A6.sqrt(DS)if A9==BM else DS/Ac[A9][A9]
	BN=[];B2=[0]*6
	def DT(ix,rm):
		B=ix;D=E(Ac[B][A]*B2[A]for A in A(B+1,6));C=Ac[B][B];F=A6.sqrt(max(.0,rm))/C;G=-D/C
		for H in A(A6.ceil(G-F-1e-09),A6.floor(G+F+1e-09)+1):
			B2[B]=H;I=C*H+D;J=rm-I*I
			if J>=-1e-09:
				if B==0:
					if E(B2[B]*DR[B][C]*B2[C]for B in A(6)for C in A(6))<=42.25+1e-12:BN.append(BX(B2))
				else:DT(B-1,max(.0,J))
	DT(5,(6.5*(1.+1e-09))**2)
	if(4,-1,-1,-1,0,-1)not in BN or C(BN)!=3495:AZ=N
	def DU(pp,rt):
		C=pow(3,-1,pp);B=[1]
		for D in A(5):B.append(B[-1]*rt%pp)
		return[E(M.ZK_NUM[D][A]*B[A]for A in A(6))*C%pp for D in A(6)]
	EX=A6.ceil(42.25*AL.G_SC)
	for Ad in(107,379,419):
		DX=L.Y(Ad);DY=[];DZ=[]
		for Da in DX:
			Db=L._cert_fiber_D(Ad,Da);EY=DU(Ad,Da)
			if Db is G:AZ=N;break
			DY.append(L.m_gs_ell_dp(Db,[EX],K=24,G=512)[0]);CQ={}
			for C4 in BN:Dc=E(C4[A]*EY[A]for A in A(6))%Ad;CQ[Dc]=CQ.get(Dc,0)+1
			DZ.append(max(CQ.values()))
		if Ad==107 and C({L._eval_poly(M.W_COEFFS,A,Ad)for A in DX})<2 or A7(A>B for(A,B)in v(DZ,DY)):AZ=N
	EZ=M.build_exact_int_geom(M.load_data()[L.EL])[0];r,m,r,Ea,r,r,r=L.ht_orbit(1,0,0,(1<<44)+1,1<<38,EZ);Ae=L.ht_orbit._last_rt;Dd=DU(m,Ae);De=-((M.U_BN254+1)%m*L._eval_poly(M.W_COEFFS,Ae,m)+2)%m;CR=L._sqrt_mod(pow(De,-1,m),m)if De else-1;Eb=Ae in L.Y(m)and CR>0 and A7(j((E(B[A]*Dd[A]for A in A(6))-C*E(B[6+A]*Dd[A]for A in A(6)))%m==0 for B in Ea)for C in(CR,m-CR))and L._cert_fiber_D(m,Ae)is not G;L.e8_orbit_flush_ir(m,Ae);Ec=[B*100**A for(A,B)in c((4,4,3,300,30000,3000000,300000000))]
	if not Eb or(m,Ae)not in L._E8_FL_C or L._E8_R2[0]*200<201*AL.B2 or A7(A<7 for A in L.m_gs_ell_dp(Ec,[100,101],K=24,G=512)):AZ=N
	Ed=1.25644;AG=i(AG and BK and AZ and DL==7. and C7==2560 and DM<=1.251 and BZ==16 and CV==17 and B4==11 and AQ==1280 and CW<=.008 and CX+.004<=1.268 and Ed<=M.C_LAT_APPLY and DC<=DE and j(A[0]!=Aa for A in CT));return l(ok=AG,emit9_e2e_ok=T,emit8_e2e_ok=i(BK),m_gs_ell_exhaustive_ok=i(AZ),e8_empty_ops=DL,e8_bulk_ir=I(DM,6),nzcv_final_row_flush_ok=i(T),emit9_flushes=Bo,emit9_ops=C(B7),emit_direct_flush_ops=BZ,flush_ir_per_rec=I(CW,6),apply_page_ops=B4,apply_body_ops=AQ,apply_ir_per_rec=I(CX,6),c_lat_apply_budget=M.C_LAT_APPLY,pages_tested=7,recs_tested=DD,executed_ir=DC,charged_ir=I(DE,2))
K={}
def q(prog,labels):
	F=labels;D=[]
	for B in prog:
		if B in K and not F:D.append(K[B]);continue
		A=G
		if B in K:A=K[B]
		else:
			for(E,I)in BL:
				H=I.match(B)
				if H:
					J=h(H.groups());A=(E,)+t(R(A)if isinstance(A,g)and A.isdigit()else A for A in J)
					if E==AC:A=(E,A[1],A[2],R(A[3],16))if C(A)>3 else(E,A[1],R(A[2],16))
					K[B]=A;break
			else:A=Aa,B;K[B]=A
		if A[0]in(AB,AA,Z,a,b,A5,A3,'bl'):D.append(A[:-1]+(F[A[-1]],))
		else:D.append(A)
	return D
class W:
	def __init__(A,P,m8,m16):A.P,A.x,A.m8,A.m16,A.Z,A.C,A.N=P,[0]*32,m8,m16,N,N,N
	def run(E,pc,stop,hook,tally):
		N=tally;I=pc;Y,B,D,M=E.P,E.x,E.m8,E.m16
		while O:
			if I in stop:return I
			if I in hook:hook[I](E);M=E.m16
			A=Y[I];C=A[0];G=I+1;N[I]=N.get(I,0)+1
			if C==e:B[A[1]]=D[B[A[3]]];B[A[2]]=D[B[A[3]]+8];B[A[3]]=B[A[3]]+A[4]&F
			elif C==f:B[A[1]]=D[B[A[3]]];B[A[2]]=D[B[A[3]]+8]
			elif C==m:D[B[A[3]]]=B[A[1]];D[B[A[3]]+8]=B[A[2]];B[A[3]]=B[A[3]]+A[4]&F
			elif C==Ah:B[A[3]]=B[A[3]]-A[4]&F;D[B[A[3]]]=B[A[1]];D[B[A[3]]+8]=B[A[2]]
			elif C==Ag:B[A[2]]=B[A[2]]-A[3]&F;D[B[A[2]]]=B[A[1]]
			elif C=='ld64b':
				J=B[A[2]]
				if J&63 or A[1]&1 or A[1]>22 or A[1]<=A[2]<A[1]+8:raise S('misaligned or invalid ld64b')
				for H in AD(8):B[A[1]+H]=D[J+8*H]
			elif C=='st64b':
				J=B[A[2]]
				if J&63 or A[1]&1 or A[1]>22 or A[1]<=A[2]<A[1]+8:raise S('misaligned or invalid st64b')
				for H in AD(8):D[J+8*H]=B[A[1]+H]
			elif C==BF:D[B[A[3]]]=B[A[1]];D[B[A[3]]+8]=B[A[2]]
			elif C==r:B[A[1]]=D[B[A[2]]];B[A[2]]=B[A[2]]+A[3]&F
			elif C==s:B[A[1]]=D[B[A[2]]+B[A[3]]&F]
			elif C==u:D[B[A[2]]]=B[A[1]];B[A[2]]=B[A[2]]+A[3]&F
			elif C==BE:B[A[1]]=B[A[2]]+(B[A[3]]<<A[4])&F
			elif C==BD:B[A[1]]=B[A[2]]+B[A[3]]&F
			elif C==p:B[A[1]]=B[A[2]]+(A[3]<<12)&F
			elif C==x:B[A[1]]=B[A[2]]+A[3]&F
			elif C==BC:B[A[1]]=B[A[2]]-(B[A[3]]<<A[4])&F
			elif C==BB:B[A[1]]=B[A[2]]-A[3]&F
			elif C==Af:B[A[1]]=-B[A[2]]&F
			elif C==B9:B[A[1]]=B[A[2]]-B[A[3]]&F
			elif C in(V,Q,'cmp',P):
				T,U=(B[A[2]],B[A[3]])if C==V else(B[A[2]],A[3])if C==Q else(B[A[1]],A[2])if C==P else(B[A[1]],B[A[2]]);K=T-U&F;E.Z,E.C,E.N=K==0,T>=U,i(K>>63)
				if C in(V,Q):B[A[1]]=K
			elif C=='tst':K=B[A[1]]&B[A[2]];E.Z=K==0;E.N=i(K>>63);E.C=N
			elif C=='orr':B[A[1]]=B[A[2]]|B[A[3]]
			elif C==B8:B[A[1]]=B[A[2]]if E.C else B[A[3]]
			elif C==Ac:B[A[1]]=B[A[2]]if E.C and not E.Z else B[A[3]]
			elif C in(AC,AZ):B[A[1]]=B[A[2]]&A[3]
			elif C=='lsr':B[A[1]]=B[A[2]]>>A[3]
			elif C=='ubfx':B[A[1]]=B[A[2]]>>A[3]&(1<<A[4])-1
			elif C==AB:B[A[1]]=4*A[2]
			elif C=='blr':
				if B[A[1]]&3:raise S('misaligned blr')
				B[30]=4*G;G=B[A[1]]>>2
			elif C=='br':
				if B[A[1]]&3:raise S('misaligned br')
				G=B[A[1]]>>2
			elif C==AA:G=A[1]
			elif C==B1:
				if B[30]==0:return
				if B[30]&3:raise S('misaligned ret')
				G=B[30]>>2
			elif C==A5:
				if B[A[1]]==0:G=A[2]
			elif C==Z:
				if not B[A[1]]>>A[2]&1:G=A[3]
			elif C==a:
				if B[A[1]]>>A[2]&1:G=A[3]
			elif C==b:
				c={'eq':E.Z,'ne':not E.Z,'hi':E.C and not E.Z,'lo':not E.C,'ls':not E.C or E.Z,'hs':E.C,'pl':not E.N}[A[1]]
				if c:G=A[2]
			elif C==B7:
				L=B[A[2]]
				if L&1:raise S('unaligned staddh')
				M[L]=M.get(L,0)+(B[A[1]]&65535)&65535
			elif C==B6:L=B[A[2]];M[L]=M.get(L,0)+(B[A[1]]&255)&255
			elif C==B5:B[A[1]]=D[B[31]+A[3]&F];B[A[2]]=D[B[31]+A[3]+8&F]
			elif C==B4:D[B[31]+A[3]&F]=B[A[1]];D[B[31]+A[3]+8&F]=B[A[2]]
			elif C==B3:B[A[1]]=D[B[A[3]]+A[4]];B[A[2]]=D[B[A[3]]+A[4]+8]
			elif C==As:B[A[1]]=D[B[A[2]]+A[3]&F]
			elif C=='ldr':B[A[1]]=D[B[A[2]]]
			elif C==Ar:B[A[1]]=D[B[A[2]]+(B[A[3]]<<3)&F]
			elif C==Aq:B[A[1]]=D[B[31]+A[2]&F]
			elif C==Ap:D[B[31]+A[2]&F]=B[A[1]]
			elif C==AY:D[B[A[2]]+A[3]&F]=B[A[1]]
			elif C==AO:D[B[A[2]]-A[3]&F]=B[A[1]]
			elif C==AN:B[A[1]]=D[B[A[2]]-A[3]&F]
			elif C==AX:D[B[A[1]]+A[2]&F]=0
			elif C=='str':D[B[A[2]]]=B[A[1]]
			elif C==AM:D[B[A[2]]+(B[A[3]]<<3)&F]=B[A[1]]
			elif C=='ldar':B[A[1]]=D[B[A[2]]]
			elif C=='bl':B[30]=4*G;G=A[1]
			elif C==AI:B[31]=B[31]-A[1]&F
			elif C==AG:B[31]=B[31]+A[1]&F
			elif C==_n:B[31]=B[31]-A[3]&F;D[B[31]]=B[A[1]];D[B[31]+8]=B[A[2]]
			elif C==AF:B[A[1]]=D[B[31]];B[A[2]]=D[B[31]+8];B[31]=B[31]+A[3]&F
			elif C==AJ:B[A[1]]=int(E.N)<<31|int(E.Z)<<30|int(E.C)<<29
			elif C==_k:R=B[A[1]];E.N=A2(R>>31&1);E.Z=A2(R>>30&1);E.C=A2(R>>29&1)
			elif C==A3:
				if B[A[1]]!=0:G=A[2]
			elif C==_p:B[A[1]]=B[31]+A[2]&F
			elif C=='ldadd':J=B[A[3]];W=D[J];D[J]=W+B[A[1]]&F;B[A[2]]=W
			elif C==Ao:B[A[1]]=B[A[2]]+(B[A[3]]>>A[4])&F
			elif C==An:B[A[1]]=B[A[2]]-(A[3]<<12)&F
			elif C==Al:B[A[1]]=A[2]&F
			elif C==AW:B[A[1]]=B[A[2]]&F
			elif C=='extr':B[A[1]]=(B[A[2]]<<64|B[A[3]])>>A[4]&F
			elif C=='sbfx':H=B[A[2]]>>A[3]&(1<<A[4])-1;B[A[1]]=H-(1<<A[4])&F if H>>A[4]-1 else H
			elif C=='mul':B[A[1]]=B[A[2]]*B[A[3]]&F
			elif C=='madd':B[A[1]]=B[A[2]]*B[A[3]]+B[A[4]]&F
			elif C=='msub':B[A[1]]=B[A[4]]-B[A[2]]*B[A[3]]&F
			elif C=='udiv':B[A[1]]=B[A[2]]//B[A[3]]if B[A[3]]else 0
			elif C==Ak:B[A[1]]=B[A[2]]<<(B[A[3]]&63)&F
			elif C=='bfi_w':X=(1<<A[4])-1<<A[3];B[A[1]]=(B[A[1]]&~X|B[A[2]]<<A[3]&X)&4294967295
			elif C==Aj:H=B[A[3]]&4294967295;B[A[1]]=D[B[A[2]]+((H-(1<<32)if H>>31 else H)<<3)&F]
			elif C==Ai:B[A[1]]=D[B[A[2]]+((B[A[3]]&4294967295)<<3)&F]
			else:raise S('instruction outside the executed set: '+g(A[1]))
			I=G
def CU(path,seed=20261124,NA=2000,shards=(((7,13),45,8,256),((61,89),94,16,8)),nstreams=3):
	AA='b1_sync_apply';u,a=nstreams,NA;AX,b,AY=BM(path);w=q(AX,b);L={}
	for AB in AY:L[AB]=L.get(AB,0)+1
	x=b[BG]-b[BH];AC=(x+2)/(x//10*8);AD=L[A8]+L[AA]+7+2.62;J=random.Random(seed);D={};AE=[{}for A in A(u)];h=[{}for A in A(u)];AF=1<<48;G=[1+A*a//4 for A in A(4)]+[a+1];AG={B:E(1<<A for A in A(3)if J.random()<1/3)for B in A(1,a+1)};H=l(rows=0,empty_rows=0,entries=0,lines=0,pages=0,switches=0);T,AH,AI,AZ,d=1<<56,1<<54,(1<<53)+(1<<30),1<<53,1<<52;y={};z=0;e=O
	try:
		for(Ab,AJ,Ac,P)in shards:
			m=P*8;n=32*m;o=[]
			for(p,F)in c(Ab):
				Ad={A:J.randrange(F)for A in A(1,a+1)};V={}
				for Q in A(1,a+1):V.setdefault(Ad[Q],[]).append(Q)
				AK=AH;AH+=(F+1)*n+4095&~4095
				for f in A(F+1):
					for AL in A(8):
						T=T+63&~63
						for R in A(4):
							r=AK+f*n+(4*AL+R)*m
							if f==F:D[r]=T;continue
							AM=[A for A in V.get(f,())if G[R]<=A<G[R+1]and not AG[A]&AL];Y=P-1 if R==3 else P;A2=-(-(G[R+1]-G[R])//Y)
							for AN in A(Y):D[r+8*AN]=T+8*bisect_left(AM,G[R]+AN*A2)
							if R==0 and D[r]&63:raise S('unaligned b1 list start')
							for Q in AM:D[T]=AF+Q;T+=8
							if R==3:D[r+8*Y]=T
				Z=[J.randrange(F)for A in A(6)];g=AI;AI+=64
				for(Ae,Af)in c(Z):D[g+8*Ae]=Af
				D[d+32*p+16]=F*n;D[d+32*p+24]=AK;o.append((F,V,Z,g))
			for Ag in A(Ac):
				AO=J.randrange(1,25);A3=[J.randrange(-559,560-AO)]+[J.randrange(-510,511)for A in A(5)];A5=AZ+32*Ag;AP=lambda vs:E((B&65535)<<16*A for(A,B)in c(vs));D[A5]=AP(A3[:4]);D[A5+8]=AP(A3[4:])
				for(p,(F,V,Z,g))in c(o):AQ=W(w,D,{});B=AQ.x;B[1],B[2],B[5],B[6],B[7],B[20],B[30]=A5,g,F,n.bit_length()-1,F*(6<<15),d+32*p,0;AQ.run(b[A9],k(),{},y);H['lines']+=1
				for AR in A(AO):
					if AR==0 and P==256:s,K,t=0,3,P-1
					else:s,K=E(1<<A for A in A(3)if J.random()<1/3),J.randrange(4);t=J.randrange(1,(P-1 if K==3 else P)+1)
					A6=J.randrange(u);AS=4*s*m;Ah=(4*s+K)*m+8*t;z=X(z,AS);AT=W(w,D,AE[A6]);B=AT.x;B[13],B[14],B[20],B[27],B[29],B[30]=AS,Ah,d,d+32*C(o),AJ,0;AT.run(b[A8],k(),{},y);H[U]+=1
					for(F,V,Z,g)in o:
						f=(E(A*B for(A,B)in v(A3,Z))+AR*Z[0])%F;Y=P-1 if K==3 else P;A2=-(-(G[K+1]-G[K])//Y);Ai=G[K]+(t*A2 if t<Y else G[K+1]-G[K]);A7=0
						for Q in V.get(f,()):
							if not AG[Q]&s and Q<Ai and Q<G[K+1]:AU=AF+Q;h[A6][AU]=h[A6].get(AU,0)+AJ&255;A7+=1
						H[A1]+=1;H[A0]+=A7;H[A4]+=A7==0
		e=AE==h
	except(Aw,S,Av):e=N
	AV=E(y.values())+64*H[U];AW=H[A1]*M.C_B1_ROW+H[A0]*M.C_HIT_LO+H['lines']*(L[A9]+1)+64*H[U];e=i(e and AV<=AW and L[A8]==16 and L[AA]==7 and L[A9]+1<=28 and x==2560 and AC<=M.C_HIT_LO and AD<=M.C_B1_ROW and z>=1<<15 and j(A[0]!=Aa for A in w));return l(ok=e,cells=E(C(A)for A in h),stats=H,seg_counts=L,row_static=I(AD,2),c_hit_lo_exact=I(AC,6),switch_allow=.0,outer_switch_ops=64,hooks_used=0,direct_apply_b1=O,exec_ir=AV,charged_ir=I(AW,2))
def verify_nonprim_hnf_witnesses():
	X=M.load_data()['pool_quad']
	if M._OHM_CACHE is G:M.is_ideal_primitive_oh([1,0,0,0,0,0],[0,1,0,0,0,0])
	P=M._OHM_CACHE
	def D(u,v):return[E(u[B]*v[C]*P[B][C][D]for B in A(6)for C in A(6))for D in A(6)]
	def F(v):return[[E(v[A]*P[A][B][C]for A in A(6))for C in A(6)]for B in A(6)]
	def Q(rows):
		B=[A[:]for A in rows];I=1;E=0
		for F in A(6):
			while O:
				G=[A for A in A(E,C(B))if B[A][F]!=0]
				if C(G)==1:
					D=G[0]
					if D!=E:B[E],B[D]=B[D],B[E]
					if B[E][F]<0:B[E]=[-A for A in B[E]]
					I*=B[E][F];E+=1;break
				D=min(G,key=lambda i:T(B[i][F]))
				if B[D][F]<0:B[D]=[-A for A in B[D]]
				K=B[D][F];L=B[D]
				for H in G:
					if H==D:continue
					M=B[H][F]//K;N=B[H]
					for J in A(F,6):N[J]-=M*L[J]
		return I
	R=[-1,-1,-1,-1,1,-1];assert[E(R[A]*M.ZK_NUM[A][B]for A in A(6))//3 for B in A(6)]==M.W_COEFFS;S=O;H=[]
	for(Y,I,J)in X['nonprim_witnesses']:
		B=Q(F(I)+F(J));U=D(I,I);Z=D(J,J);a=D(R,U);V=T(Q(F([Z[A]+(M.U_BN254+1)*a[A]+2*U[A]for A in A(6)])));K=V%(B*B)==0;b=V//(B*B)if K else 0;L=0;N=b
		while N>0 and N&1==0:L+=1;N>>=1
		W=B==Y and K and L in(0,3,6);S&=W;H.append(l(N_I=B,divides_Ng_sq=K,v2_NJ=L,ok=W))
	return l(ok=S,n_checked=C(H),witnesses=H)
def CV(path,seed=20261129,NA=2400,primes=(7,61,89,4001),nstreams=3):
	r='b1c_apply_end';s,A9,a,e='real_entries',path,'b1c_row',nstreams;AA,H,AB=y(A9,'b1c_');t=q(AA,H);Q={}
	for u in AB:Q[u]=Q.get(u,0)+1
	f=H[r]-H['b1c_apply'];v=(f+2)/(f//10*8);g=Q[a]/2+7+1.13;R=random.Random(seed);D={};w=[{}for A in A(e)];h=[{}for A in A(e)];x,J,z,K=1<<48,1<<56,1<<54,1<<52;A0,A2=1<<50,(1<<50)+4096;A3={};F=l(rows=0,empty_rows=0,real_entries=0,pad_entries=0,pages=0,switches=0);T=O
	for b in A(256):D[A0+8*b]=4*(H[r]-10*b)
	for(b,AC)in c(('b1c_t0','b1c_t1','b1c_t2','b1c_t3','b1c_t4','b1c_t5','b1c_t6','b1c_t7')):D[A2+8*b]=4*H[AC]
	try:
		d=[]
		for(G,B)in c(primes):
			L={}
			for V in A(1,NA+1):L.setdefault(R.randrange(B),[]).append(V)
			m=z;z+=16*B+4095&~4095
			for n in A(B):
				J=J+63&~63;D[m+16*n]=J;X=L.get(n,())
				for V in X:D[J]=x+V;J+=8
				D[m+16*n+8]=J
			D[K+32*G+16]=16*B;D[K+32*G+24]=m;d.append((B,L))
		for _ in A(12):
			AD=R.randrange(5,25);o=[]
			for(G,(B,L))in c(d):Y=R.randrange(B);Z=R.randrange(1,B);D[K+32*G]=16*((Y-Z)%B);D[K+32*G+8]=16*Z;o.append([Y,Z])
			for _ in A(AD):
				p=R.randrange(e);A5=W(t,D,w[p]);P=A5.x;P[8],P[9],P[10],P[11],P[29],P[30]=A0,A2,K+32*C(d),K,19,0;A5.run(H[a],k(),{},A3);F[U]+=1
				for(G,(B,L))in c(d):
					Y,Z=o[G];X=L.get(Y,())
					for V in X:A6=x+V;h[p][A6]=h[p].get(A6,0)+19&255
					F[A1]+=1;F[A4]+=C(X)==0;F[s]+=C(X);o[G][0]=(Y+Z)%B
		T=w==h
	except(Aw,S,Av):T=N
	A7=E(A3.values())+64*F[U];A8=F[A1]*M.C_B1C_ROW+F[s]*M.C_HIT_LO+64*F[U];T=i(T and F[A4]>0 and Q[a]==26 and f==2560 and v<=M.C_HIT_LO and g<=M.C_B1C_ROW and A7<=A8 and j(A[0]!=Aa for A in t));return l(ok=T,stats=F,b1c_row_ops=Q[a],c_hit_exact=I(v,6),c_b1c_row_avg=I(g,4),c_b1c_row_wc=I(g,4),c_b1c_row_budget=M.C_B1C_ROW,switch_allow=.0,outer_switch_ops=64,hooks_used=0,direct_apply_b1c=O,exec_ir=A7,charged_ir=I(A8,2))
def _ht_load(raw):
	import json,lzma,base64 as X;Q,Y,K=lzma.decompress(__import__('model_bn254_v6').b94d(raw)).partition(b'\n');F=json.loads(Q);H,G,I,L,O=F['R'],F['G'],F['kw'],F['stw'],F['iuw'];M=C(I);B=0;J=H*M;D=H*G;S=[R.from_bytes(K[B+A:B+A+L],'little')for A in A(0,J*L,L)];B+=J*L;P=[]
	for N in A(M):T=[K[B+A*D:B+A*D+D]for A in A(I[N])];B+=I[N]*D;P.append([E(T[A][B]<<8*(I[N]-1-A)for A in A(I[N]))for B in A(D)])
	U=K[B:B+J*G];B+=J*G;D=J*G;V=[K[B+A*D:B+A*D+D]for A in A(O)];W=[E(V[A][B]<<8*(O-1-A)for A in A(O))+F['iu0']for B in A(D)];return{d:F[d],'runs':[[[F['M'][B],S[C*M+B],[[P[B][C*G+A],U[(B*H+C)*G+A],W[(B*H+C)*G+A]]for A in A(G)]]for B in A(M)]for C in A(H)]}
def verify_ht_pool(lat,extrap_factor=G):
	Z=extrap_factor;H=lat;import json,lzma,base64;a=_ht_load((Path(__file__).resolve().parent/'ht_pool.b85').read_bytes());B,K=a['runs'],a[d];b=H['prod_256orb_run'];s=H['prod_256orb_strata_ht'];t=B[b-1];P=0
	for(u,((L,N,U),(w,x,Q)))in c(v(t,s)):
		if L!=w or C(Q)==C(U)and N!=x or C(Q)>C(U):P+=1;continue
		for((y,z,A0),(A1,A2,A3))in v(U[:C(Q)],Q):
			if K[u]+2*y!=A1 or z!=A2 or T(A0-A3*1e6)>J:P+=1
	D=8*C(B);e=[(B[0][A][0],E(B[A][1]for B in B),[(K[A]+2*C,D,E/1e6)for B in B for(C,D,E)in B[A][2]])for A in A(C(K))];f=V=Y
	for(L,N,R)in e:F=L*(D-J)/(N-J);f+=F*E(B*C/A for(A,B,C)in R)/D;V+=F*E(B/A for(A,B,C)in R)/D
	S=f/V;g=Y
	for(L,N,R)in e:F=L*(D-J)/(N-J);h=[B/A*(C-S)for(A,B,C)in R];W=E(h)/D;A4=E((A-W)**2 for A in h)/(D-1);i=F*F/(D-2.);g+=(F*F+i)*(A4/D)+i*W*W
	X=sqrt(g)/V;O=Z if Z is not G else H['prod_256orb_extrap_factor'];k=H['prod_256orb_gauss_wmean_ht_ir'];m=H['prod_256orb_gauss_se_strat_ir'];n=k+3.*m;A5=O*(S+3.*X);o=S+(O-J)*n+O*3.*X
	def A6(strata,Kd):
		I=strata;A=Kd;K=D=Y
		for(F,G,C)in I:B=F*(A-J)/(G-J);K+=B*E(B*C/A for(A,B,C)in C)/A;D+=B*E(B/A for(A,B,C)in C)/A
		L=K/D;M=Y
		for(F,G,C)in I:B=F*(A-J)/(G-J);N=[B/A*(C-L)for(A,B,C)in C];H=E(N)/A;M+=(B*B+B*B/(A-2.))*(E((A-H)**2 for A in N)/(A-1)/A)+B*B/(A-2.)*H*H
		return L,sqrt(M)/D
	p=[];q=[]
	for A7 in B:r,A8=A6([(B,C,[(K[A]+2*B,C,D/1e6)for(B,C,D)in D])for(A,(B,C,D))in c(A7)],8);p.append(I(r,3));q.append(I(O*(r+3.*A8),3))
	A9=P==0 and o<=M.C_LAT_LEAF and C(B)==16 and j(C(A)==32 for A in B);return l(ok=A9,runs=C(B),orbits=E(C(B[D][2])for B in B for D in A(C(K))),replay_run=b,replay_errs=P,pooled_R=I(S,4),pooled_SE=I(X,4),extrap_factor=O,live_gauss_wmean=I(k,4),live_gauss_se=I(m,4),live_gauss_ub=I(n,4),pooled_bound_uniform_103=I(A5,4),pooled_bound=I(o,4),c_lat_leaf=M.C_LAT_LEAF,per_run_R=p,per_run_bound_uniform_103=q)
def verify_fb_swap(d):
	import re as U;V=d+_G;X=AL.ko(V).read();Q=lambda n:U.search(f"//@seg {n}\\n(.*?)//@end",X,U.S).group(1);g,u,h,j,A8,A9=Q(CC),Q(_H),Q(AK),Q('body_2'),Q('body_3'),Q('k0_body');Y='#416'not in j and'[x17]'not in j and'mov x1, #8'in A8 and not U.search('\\b[xw]1,',j+A9)and'ldr x8'not in g and'ldadd x1, x0, [x2]'in g and'b emit_direct_flush'in u and'bl e9_spill_push'in h and'lat_sync_apply'not in X and'wfe'not in X and'ldaxr'not in X;a=lambda s:[A.strip()for A in s.splitlines()if A.strip()and not A.strip().endswith(':')];v=a(g)+['b .Ld']+a(u+h);b,w,m=y(V,_D);x=C(v);z=x+C(b);A0={AS:4,AP:7,AK:9,BP:22,'.Ld':z};A0.update({A:x+B for(A,B)in w.items()});AA=q(v+b,A0);n,AB,m=y(V,_A);A1,AC,m=y(V,_I);AD,AE,m=y(V,_E);K=l(AB);K.update({A:C(n)+B for(A,B)in AC.items()});AF=C(n)+C(A1);K.update({A:AF+B for(A,B)in AE.items()});A2=q(n+A1+AD,K);B={};D,c,P,F=1<<48,1<<50,1<<54,1<<46;o=P+65536;AG=P+131072;p=F+1024;R=F+2048;B[F+400]=p;B[p]=AG;B[p+8]=R;B[R+8]=0;B[R+16]=0;B[F+480]=19;B[F+488]=0xcafebabe12345678;r={1:{},2:{}};e={1:{},2:{}}
	for(H,S,L)in((1,P,D),(2,o,D+8)):
		B[L]=S+64+32696;B[S]=L;B[S+24]=H
		for M in A(4087):A3=D+H*10000+M;B[S+64+8*M]=A3;e[H][A3]=19
	Z={}
	for(H,L)in((1,D),(2,D+8)):
		for M in A(3):B[c+8*M]=D+H*10000+4087+M;e[H][D+H*10000+4087+M]=19
		for M in A(3):
			J=W(AA,B,G);J.x[1]=8;J.x[2]=L;J.x[5]=c+8*M;J.x[26]=8;J.x[27]=8;J.x[31]=F;J.x[30]=305419896;J.run(0,{z},{},{})
			if M==1:
				T=B[L]-64;Z[H]=T
				if T%65536!=0 or T+64>>15&1!=0 or J.x[2]!=L+8 or J.x[30]!=305419896 or J.x[31]!=F:Y=N
	if B[D]!=Z[1]+72 or B[D+8]!=Z[2]+72 or B[Z[1]+64]!=D+14089 or B[Z[2]+64]!=D+24089 or B[P+32768]!=D+14088 or B[o+32768]!=D+24088:Y=N
	for(H,S,L)in((1,P,D),(2,o,D+8)):
		E=W(A2,B,r[H]);E.x[22]=R+8*H;E.x[24]=L;E.x[25]=S+64;E.x[21]=19;E.x[26]=4*K[_B];E.x[27]=4*K[_C];E.x[31]=F;E.run(K[_A],k(),{},{})
		if B[L]!=S+64 or B[R+8*H]!=0:Y=N
	AH=Q(CB);AI=U.search('\\.Lfl_last:\\n(.*?b emit_direct_flush)',X,U.S).group(1);A4=a(AH)+[AT,AR]+a(AI+h);A5=C(A4);f=A5+C(b);s=f+1;A6={AQ:4,_c:6,AK:8,BP:21,AU:f,AV:s};A6.update({A:A5+B for(A,B)in w.items()});AJ=q(A4+b,A6)
	for(t,AM)in((O,s),(N,f)):
		B[D]=P+64+32704;B[c]=D+14088;B[R+8]=0;A7={};I=W(AJ,B,G);I.x[1]=8;I.x[2]=D;I.x[5]=c;I.x[31]=F;I.x[30]=305419896;I.N=t;I.Z=N;I.C=not t;AN=I.run(0,{f,s},{},{});T=B[D]-64;E=W(A2,B,A7);E.x[22]=R+8;E.x[24]=D;E.x[25]=P+64;E.x[21]=19;E.x[26]=4*K[_B];E.x[27]=4*K[_C];E.x[31]=F;E.run(K[_A],k(),{},{})
		if AN!=AM or I.N!=t or T%65536!=0 or T+64>>15&1!=0 or B[D]!=P+64 or I.x[30]!=305419896 or I.x[31]!=F or B[F+488]!=0xcafebabe12345678 or A7.get(D+14088)!=19:Y=N
	return i(Y and r[1]==e[1]and r[2]==e[2])
def verify_dist_handoff(d):
	x='e8_owner_drain';import re as z,stor_bound as A0;N=d+_G;AT=AL.ko(N).read();f=lambda n:z.search(f"//@seg {n}\\n(.*?)//@end",AT,z.S).group(1);A1=lambda s:[A.strip()for A in s.splitlines()if A.strip()and not A.strip().endswith(':')];A2=A1(f(CC))+['b .Ld']+A1(f(_H)+f(AK));A3,AU,Y=y(N,_D);g=C(A2);A4=g+C(A3);A5={AS:4,AP:7,AK:9,BP:22,'.Ld':A4};A5.update({A:g+B for(A,B)in AU.items()});AV=q(A2+A3,A5);h,AW,Y=y(N,_A);A6,AX,Y=y(N,_I);A7,A8,Y=y(N,_E);O=l(AW);O.update({A:C(h)+B for(A,B)in AX.items()});AY=C(h)+C(A6);O.update({A:AY+B for(A,B)in A8.items()});AZ=q(h+A6+A7,O);A9,Aa,Y=y(N,x);P=l(Aa);P.update({A:C(A9)+B for(A,B)in A8.items()});Ab=q(A9+A7,P);Q,R,Z,m,n,AA=1<<48,1<<50,1<<51,1<<52,1<<54,1<<53;S=n+1048576;a=1<<46;D={m:S,m+8:Z,a+400:m,a+480:19};T={1:{},2:{},3:{}};K={1:{},2:{},3:{}};U,V=4089,248;X={}
	for B in(1,2,3):b=n+B*65536;X[B]=b;H=R+8*B;D[H]=b+64;D[b]=H;D[b+24]=B;D[Z+8*B]=0
	o=0;p=0;r=[]
	for(B,Ac)in((1,2*U+7),(2,U)):
		H=R+8*B;L=W(AV,D,G);L.x[1]=8;L.x[26]=8;L.x[27]=8;L.x[31]=a
		for s in A(Ac):
			M=Q+B*200000+s;D[AA+8*s]=M;K[B][M]=K[B].get(M,0)+19&255;L.x[2]=H;L.x[5]=AA+8*s;J={};L.run(0,{A4},{},J);AB=E(B for(A,B)in J.items()if A>=g)
			if AB:o+=1;p+=AB;r.append(D[H]-64)
	AC=o==3 and p==51 and j(A%65536==0 and A+64>>15&1==0 for A in r)and r==[S,S+65536,S+131072]and D[X[1]+32768]==Q+200000+4088 and D[S+32768]==Q+200000+8177 and D[X[2]+32768]==Q+400000+4088;c={}
	for B in(1,2,3):F=W(AZ,D,T[B]);F.x[22]=Z+8*B;F.x[24]=R+8*B;F.x[25]=X[B]+64;F.x[21]=19;F.x[26]=4*O[_B];F.x[27]=4*O[_C];F.x[31]=a;J={};F.run(O[_A],k(),{},J);c[B]=E(J.values())
	e={}
	for(B,AD,AE)in((1,17,V+7),(2,11,V),(3,0,0)):
		t=n+(10+B)*65536;H=R+80+8*B;D[H]=t+64+8*AE
		for AF in A(AE):M=Q+B*200000+90000+AF;D[t+64+8*AF]=M;K[B][M]=K[B].get(M,0)+AD&255
		F=W(Ab,D,T[B]);F.x[22]=H;F.x[23]=t+64;F.x[21]=AD;F.x[26]=4*P[_B];F.x[27]=4*P[_C];J={};F.run(P[x],k(),{},J);e[B]=E(J.values())
	AG=A0.main();u=p//o;v=c[3];AH=c[2];AI=c[1];w=5148.;AJ=max(v,AH-w,AI-2.*w-8.75);AM=AJ*float(A0.N_SC)/float((1<<61)//65536);Ad=15.;AN=Ad+u+w+AM;AO=AN/U;AQ=e[3];AR=max(e[1]-1.25*(V+7),e[2]-1.25*V);Ae=j(D[Z+8*A]==0 and D[R+8*A]==X[A]+64 for A in(1,2,3));Af=i(AC and Ae and T[1]==K[1]and T[2]==K[2]and T[3]==K[3]and u==17 and v==6 and AQ==4 and AO<=1.272 and AR<=26. and AG['ok']);return l(ok=Af,integrated_e0_emit_resume_ok=i(AC),e9_page_stride_bytes=65536,e9_flush_wrap_ir=15,e9_spill_push_ir=u,e9_owner_drain_empty_ir=v,e9_owner_drain_1pg_ir=AH,e9_owner_drain_2pg_7tail_ir=AI,e9_owner_wc_batch_ov_ir=I(AJ,2),e9_batch_amort_ir_per_page=I(AM,2),e9_total_ir_per_page=I(AN,2),e9_ir_per_hit=I(AO,5),e9_charged_per_hit=1.272,e8_owner_drain_empty_ir=AQ,e8_charged_empty_ir=4.,e8_fixed_ir_per_flush=I(AR,2),e8_charged_fixed_ir=26.,e9_spill_slab_log2=61,emitter_log2=I(AG['emitter_log2'],4),hooks_used=0,e0_score_ram_mapped=False,owners_tested=3,hits_verified=2*U+7+U+2*V+7,cross_owner_leaks=0)