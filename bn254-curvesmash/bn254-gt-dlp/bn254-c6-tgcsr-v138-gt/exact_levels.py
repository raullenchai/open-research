U='ctrl_max_over';V='ctrl_runs_over_0024';T='zero_or_dup';S='missing';R='exact_levels';L='max_over';Q='exact_nodes';P=tuple;G=set;I=max;D=len;C=1.;E=sum;A=range;import math as H,random,json,sys,time;from fractions import Fraction as F;W,j,M=1<<32,1<<38,(1<<64)-1
def h(r2):
	B=r2-1
	if B==0:return H.isqrt(1<<52)+1
	A=64-B.bit_length();C=B<<A>>53;D=(C+1<<53-A)-1 if A<=53 else C>>A-53;return H.isqrt(D+1<<52)+1
def K(G):
	E=D(G);F=[1]+[0]*E;H=[[0]*E for A in A(E)]
	for B in A(E):
		for C in A(B+1):
			I=G[B][C]
			for J in A(C):I=(F[J+1]*I-H[B][J]*H[C][J])//F[J]
			if C<B:H[B][C]=I
			else:F[B+1]=I
	return F,H
def k(G,T,exact):
	C=12;B,V=K(G);l=[[(V[D][A]<<32)//B[A+1]if D>A else 0 for A in A(C)]for D in A(C)];X=[min(M,(B[A+1]<<64)//(B[A]*T))for A in A(C)];m=[((B[A]*T<<38)+B[A+1]-1)//B[A+1]for A in A(C)];I=[0]*C
	for D in A(C-1,-1,-1):I[D]=H.isqrt((B[D]*T+B[D+1]-1)//B[D+1])+1+E((I[A]+1)//2 for A in A(D+1,C))
	n=[E(I[A]for A in A(B+1,C))+1 for B in A(C)];S=(B[2]<<38)//(B[1]*T);o=[exact and B[A+1]>=T*B[A]for A in A(C)];F=[0]*C;Y=[];Z=dict(exact_nodes=0)
	def J(k,rem,az):
		G=az;I=rem;K=-E(l[A][k]*F[A]for A in A(k+1,C))
		if o[k]:
			Z[Q]+=1;p=E(V[A][k]*F[A]for A in A(k+1,C));a=T*B[k]*B[k+1];b=I*a;L,M=divmod(-p,B[k+1])
			if M==0 and I==j and B[k+1]==T*B[k]and(not G or L-1>=0):F[k]=L-1;J(k-1,0,G and L-1==0)
			for(D,c)in((L,M),(L+1,B[k+1]-M)):
				if G and D<0:continue
				d=j*c*c
				if d<=b:F[k]=D;J(k-1,(b-d)//a,G and D==0)
			F[k]=0;return
		q=(I*m[k]>>64)+1;e=h(q);N=n[k];H=(1 if k==0 else 0)if G else K-N-e+W-1>>32;O=K+N+e>>32
		if k==0:
			for D in A(H,O+1):F[0]=D;Y.append(P(F))
		elif k==1:
			M=O-H+1;R=abs((H<<32)-K)>>13;U=I+(2*M*N*S>>32)+2+937*(O-H)+1-(R*R*X[1]>>64);f=((2*H+1)*W-2*K)*S>>32
			for D in A(H,O+1):
				if U>=0:F[1]=D;J(0,U,G and D==0)
				U-=f;f+=2*S
		else:
			for D in A(H,O+1):
				g=abs((D<<32)-K);R=(g-N if g>N else 0)>>13;i=R*R*X[k]>>64
				if i<=I:F[k]=D;J(k-1,I-i,G and D==0)
		F[k]=0
	J(C-1,j,True);return Y,Z,B
def b(G,T):
	B=12;C,E=K(G);R=[F(C[A+1],C[A])for A in A(B)];S=[[F(E[D][A],C[A+1])for A in A(B)]for D in A(B)];I=[];D=[0]*B;M=[C[A+1]for A in A(B)];N=[[E[A][C]for A in A(B)]for C in A(B)];J=H.lcm(*(C[A]*C[A+1]for A in A(B)));O=[J//(C[A]*C[A+1])for A in A(B)];Q=H.isqrt
	def L(k,rem):
		C=M[k];F=O[k];E=0;K=N[k]
		for G in A(k+1,B):E+=K[G]*D[G]
		H=Q(rem//F)
		for J in A((-E-H+C-1)//C,(-E+H)//C+1):
			D[k]=J
			if k:L(k-1,rem-F*(J*C+E)**2)
			else:I.append(P(D))
		D[k]=0
	L(B-1,T*J);return I
def O(x):
	for A in x:
		if A:return x if A>0 else P(-A for A in x)
	return x
o=[[1/30,1/25,1/28,1.3,C,.8,2.5,1.9,1.5,1.15,.9,3.],[1/20,1/22,1/18,C,.78,2.2,1.7,1.3,C,4.,3.,2.3],[1/40,1/35,1/30,.9,1.6,1.25,.95,.75,1.8,1.4,1.05,2.6],[1/12,1/15,1/10,2.9,2.2,1.7,1.3,C,.76,.6,.5,.45],[1/60,1/50,1/45,1.01,.76,.6,.5,1.2,.9,3.5,2.6,2.]]
def main(runs=16,seed=7):
	c=time.time();P=random.Random(seed);B=dict(runs=0,ref_points=0,exact_levels=0,exact_nodes=0,missing=0,extra=0,zero_or_dup=0,max_over=-C,ctrl_runs_over_0024=0,ctrl_max_over=-C)
	for d in A(runs):e=o[d%D(o)];F=P.randrange(1<<23,1<<25);M=[I(1,H.isqrt(int(A*F)))for A in e];W=[[M[B]if A==B else P.randint(-(M[A]//2),M[A]//2)if A<B else 0 for A in A(12)]for B in A(12)];K=[[E(W[B][A]*W[C][A]for A in A(12))for C in A(12)]for B in A(12)];N=G(O(A)for A in b(K,F)if any(A));J,f,X=k(K,F,True);Y=G(J);g=H.sumprod;Z=lambda x:E(x[A]*g(K[A],x)for A in A(12));B['runs']+=1;B['ref_points']+=D(N);B[Q]+=f[Q];B[R]+=E(X[A+1]>=F*X[A]for A in A(3,12));B[S]+=D(N-G(O(A)for A in Y));B['extra']+=D(G(O(A)for A in Y)-N);B[T]+=E(not any(A)for A in J)+D(J)-D(G(O(A)for A in J));B[L]=I(B[L],I((Z(A)/F-1 for A in J),default=-C));h,i,i=k(K,F,False);a=I((Z(A)/F-1 for A in h),default=-C);B[V]+=a>.0024;B[U]=I(B[U],a)
	B['ok']=B[S]==0 and B[T]==0 and B[L]<=.0024 and B[R]>0 and B[V]>0;B['seconds']=round(time.time()-c,3);return B
if __name__=='__main__':B=main();print(json.dumps(B));sys.exit(0 if B['ok']else 1)
def verify_cells_theta(desc_data,rmax=117):import descent_bn254_v6 as D;return D.verify_cells_theta(desc_data,rmax)
def verify_descent_b2_fp_dfs(M,DESC,seed=20261210,which='core'):
	t0=time.time();import v20_lat_b2 as V2,fd_bounds as FD;rn,sp,sq,lg,cl,ev,sm,Y=round,H.sumprod,H.sqrt,H.log,H.ceil,V2._eval_poly,V2._sqrt_mod,V2.Y;g=random.Random(seed);dat=M.load_data();wt=M.load_witnesses();ce={int(a):v for a,v in dat['descent']['cells'].items()};G6=M.build_exact_int_geom(dat['t4_geom'])[0];I6=[[int(i==x)for x in A(6)]for i in A(6)];FP,AE,SH=V2.FP_CL,V2.AE,DESC.SIEVE_HIT;A4=((9,32),(5,16),(3,8),(7,16),(1,2),(19,32),(11,16),(3,4),(4,5),(27,32),(7,8),(9,10),(23,25));DF,LF,M6=105e5,9.,(1<<64)-1;VD=[H.pi**(d/2.)/H.gamma(d/2.+1.)for d in A(13)];rl=lambda B:DESC.bareiss_lll_12d(B,I6,1,1,False,9,32,A4[1:])
	def hv(q,s,r):
		i3=pow(3,-1,q);u=[1]
		for _ in A(5):u.append(u[-1]*s%q)
		z=[E(M.ZK_NUM[b][a]*u[a]for a in A(6))*i3%q for b in A(6)];return z+[(-r*a)%q for a in z]
	def sqr(q,s,r):
		h_=hv(q,s,r);i0=pow(h_[0],-1,q);hq=q>>1;Bm=[[q if x==0 else 0 for x in A(12)]]+[[((-h_[i]*i0%q)-(q if(-h_[i]*i0%q)>hq else 0))if x==0 else int(x==i)for x in A(12)]for i in A(1,12)]
		return DESC.bareiss_lll_12d(Bm,G6,1,1,False,11,40,((9,10),))
	sf,sg,sb=[],[],[]
	for sd,qs,ss,rs in wt['special_q']:
		qi=M.b62d(qs)
		if qi.bit_length()>175:continue
		sb.append(qi.bit_length());(sf if sd=='f'else sg).append(sqr(qi,M.b62d(ss),M.b62d(rs)))
	sa=[x for pr in zip(sf,sg)for x in pr];ie=0;WC,FC=M.W_COEFFS,M.F_REC_COEFFS
	def _rt(pl,p):
		xp=M._ppowmod([0,1],p,pl,p)
		if D(xp)<2:xp+=[0]*(2-D(xp))
		xp[1]=(xp[1]-1)%p;gp=M._pgcd(xp,pl,p);return M._roots_mod(gp,p)if D(gp)>1 else[]
	def ir(p,sd,uv=M.U_BN254):
		cs=[]
		for s in Y(p):
			if sd=='g':
				S=-((uv+1)*ev(WC,s,p)+2)%p
				if S:
					r0=sm(pow(S,-1,p),p)
					if r0>0:cs+=((s,r0),(s,p-r0))
			else:
				for tv in _rt([ev(FC[d],s,p)for d in(0,2,4,6,8)],p):
					r0=sm(tv,p)
					if r0>0:cs+=((s,r0),(s,p-r0))
		return cs
	def nx(nb,sd,uv=M.U_BN254):
		nonlocal ie
		while 1:
			p=g.randrange(1<<(nb-1),1<<nb)|1
			if not M._isp(p):continue
			cs=ir(p,sd,uv)
			if cs:
				s,rv=g.choice(cs)
				if ev(M.H_COEFFS,s,p):ie+=1
				if sd=='g':
					if(((uv+1)*ev(WC,s,p)+2)*rv*rv+1)%p:ie+=1
				elif E(ev(FC[d],s,p)*pow(rv,d,p)for d in(0,2,4,6,8))%p:ie+=1
				return p,s,rv
	def pb(Bq,p,s_,rp):
		hp=hv(p,s_,rp);cc=[sp(Bq[x],hp)%p for x in A(12)];pv=next((x for x in A(12)if cc[x]),-1)
		if pv<0:return None,None
		ip=pow(cc[pv],-1,p);h2=p>>1;Bp=[]
		for x in A(12):
			rw=[0]*12
			if x==pv:rw[pv]=p
			else:rw[x]=1;v=(-cc[x]*ip)%p;rw[pv]=v-p if v>h2 else v
			Bp.append(rw)
		if pv:Bp[0],Bp[pv]=Bp[pv],Bp[0]
		return Bp,hp
	def gv(Bd,R,p):Nd=[.5*VD[d]*(R**d)*sq(Bd[12-d])/p for d in A(13)];return LF+(FP[11]+E(FP[c]*(Nd[11-c]+2.*Nd[10-c])for c in A(10))+FP[10]*(Nd[1]+2.))/(ce[R]/p)
	def df(Br,R,co=False):
		Gm=[[sp(Br[i],Br[x])for x in A(12)]for i in A(12)];T=R*R;Bd,Vm=K(Gm);lt=[[(Vm[a][c]<<32)//Bd[c+1]for a in A(c+1,12)]for c in A(12)];l01,l02,l0h,l12,l1h=lt[0][0],lt[0][1],lt[0][2:],lt[1][0],lt[1][1:];Xm=[min(M6,(Bd[a+1]<<64)//(Bd[a]*T))for a in A(12)];mm=[((Bd[a]*T<<38)+Bd[a+1]-1)//Bd[a+1]for a in A(12)];Ib=[0]*12
		for d in A(11,-1,-1):Ib[d]=H.isqrt((Bd[d]*T+Bd[d+1]-1)//Bd[d+1])+1+E((Ib[a]+1)//2 for a in A(d+1,12))
		nn=[E(Ib[a]for a in A(c+1,12))+1 for c in A(12)];Sv=(Bd[2]<<38)//(Bd[1]*T);tS=2*Sv;oo=[Bd[a+1]>=T*Bd[a]for a in A(12)];m0,m1,N0,N1,X1,X2,o0,o1=mm[0],mm[1],nn[0],nn[1],Xm[1],Xm[2],oo[0],oo[1];NW,NW1=W-1-N0,W-1-N1;Fv,BY,Cb=[0]*12,[0]*12,[0]*12;ex=ht=er=ck=0;pt=[];u4=1<<40;u4m=u4-1;bl_=int.bit_length;AE_=AE;AEs=[AE_[(64-b)<<11:(65-b)<<11]for b in A(65)]
		def J(lv,rm,az):
			nonlocal ex,ht,er,ck;BY[lv]+=1;Kc=-sp(lt[lv],Fv[lv+1:])if lv<11 else 0
			if oo[lv]:
				ex+=1;pe=E(Vm[a][lv]*Fv[a]for a in A(lv+1,12));ae=T*Bd[lv]*Bd[lv+1];be=rm*ae;Le,Me=divmod(-pe,Bd[lv+1]);m_1=int(lv==0)
				def em(dv,nr):
					nonlocal ht;Fv[lv]=dv
					if lv:J(lv-1,nr,az and dv==0)
					else:
						ht+=1
						if co:pt.append(P(Fv))
				if Me==0 and rm==j and Bd[lv+1]==T*Bd[lv]and(not az or Le-1>=m_1):em(Le-1,0)
				for De,cx in((Le,Me),(Le+1,Bd[lv+1]-Me)):
					if(not az or De>=m_1)and j*cx*cx<=be:em(De,(be-j*cx*cx)//ae)
				Fv[lv]=0;return
			qr=(rm*mm[lv]>>64)+1
			if qr<1 or qr>=u4:er+=1;return
			al=qr-1;b_=bl_(al);e_=AEs[b_][al>>(b_-11)if b_>=11 else al<<(11-b_)if b_ else 0];Nk=nn[lv];H0=int(lv==0)if az else(Kc-Nk-e_+W-1)>>32;O0=(Kc+Nk+e_)>>32
			if H0>O0:return
			if lv==0:
				ht+=O0-H0+1
				if co:
					for Dv in A(H0,O0+1):Fv[0]=Dv;pt.append(P(Fv))
			elif lv==1:
				Ml=O0-H0+1
				if Ml>937:er+=1
				Rf=abs((H0<<32)-Kc)>>13;U_=rm+(2*Ml*Nk*Sv>>32)+2+937*(O0-H0)+1-(Rf*Rf*X1>>64);fc=((2*H0+1)*W-2*Kc)*Sv>>32;j0=-sp(lt[0][1:],Fv[2:])-l01*H0
				for Dv in A(H0,O0+1):
					if U_>=0:
						if o0:Fv[1]=Dv;J(0,U_,az and Dv==0)
						else:
							BY[0]+=1;q0=U_*m0>>64
							if q0>=u4m:er+=1
							else:
								b0=bl_(q0);e0=AEs[b0][q0>>(b0-11)if b0>=11 else q0<<(11-b0)if b0 else 0];H1=1 if az and Dv==0 else(j0+NW-e0)>>32;O1=(j0+N0+e0)>>32
								if H1<=O1:
									dh=O1-H1+1;ht+=dh
									if dh>128:ck+=(dh-1)>>7
									if co:
										Fv[1]=Dv
										for D0 in A(H1,O1+1):Fv[0]=D0;pt.append(P(Fv))
					else:Cb[0]+=1
					U_-=fc;fc+=tS;j0-=l01
			elif lv==2 and not o1 and not o0 and not co:
				f3=Fv[3:];k1b=-sp(l1h,f3)-l12*H0;j0b=-sp(l0h,f3)-l02*H0;by1=cb1=by0=cb0=hl=0;_r=A;_A=AEs
				for Dv in _r(H0,O0+1):
					gd=(Dv<<32)-Kc
					if gd<0:gd=-gd
					Rd=(gd-Nk if gd>Nk else 0)>>13;id_=Rd*Rd*X2>>64
					if id_<=rm:
						r1=rm-id_;by1+=1;q1=(r1*m1>>64)+1
						if q1<1 or q1>=u4:er+=1
						else:
							a1=q1-1;b1=bl_(a1);e1=_A[b1][a1>>(b1-11)if b1>=11 else a1<<(11-b1)if b1 else 0];az1=az and Dv==0;H1=0 if az1 else(k1b+NW1-e1)>>32;O1=(k1b+N1+e1)>>32
							if H1<=O1:
								Ml=O1-H1+1
								if Ml>937:er+=1
								Rf=(H1<<32)-k1b
								if Rf<0:Rf=-Rf
								U_=r1+(2*Ml*N1*Sv>>32)+2+937*(O1-H1)+1-((Rf>>13)*(Rf>>13)*X1>>64);fc=((2*H1+1)*W-2*k1b)*Sv>>32;j0=j0b-l01*H1
								for ki_ in _r(Ml):
									if U_>=0:
										by0+=1;q0=U_*m0>>64
										if q0>=u4m:er+=1
										else:
											b0=bl_(q0);e0=_A[b0][q0>>(b0-11)if b0>=11 else q0<<(11-b0)if b0 else 0];dh=((j0+N0+e0)>>32)-(1 if az1 and H1+ki_==0 else(j0+NW-e0)>>32)+1
											if dh>0:
												hl+=dh
												if dh>128:ck+=(dh-1)>>7
									else:
										if fc>=0:cb0+=Ml-ki_;break
										cb0+=1
									U_-=fc;fc+=tS;j0-=l01
					else:cb1+=1
					k1b-=l12;j0b-=l02
				BY[1]+=by1;Cb[1]+=cb1;BY[0]+=by0;Cb[0]+=cb0;ht+=hl
			else:
				Xk=Xm[lv]
				for Dv in A(H0,O0+1):
					gd=abs((Dv<<32)-Kc);Rd=(gd-Nk if gd>Nk else 0)>>13;id_=Rd*Rd*Xk>>64
					if id_<=rm:Fv[lv]=Dv;J(lv-1,rm-id_,az and Dv==0)
					else:Cb[lv-1]+=1
			Fv[lv]=0
		J(11,j,True);return E(FP[c]*(BY[c]+Cb[c])for c in A(12))+1960*ex+18*ck+LF*ht,ht,ex,er,pt,Gm,Bd
	def r1(Bq,R,nb,sd,uv=M.U_BN254):p,s_,rp=nx(nb,sd,uv);Br=rl(pb(Bq,p,s_,rp)[0]);to,h0,en,e_,_,_,Bd=df(Br,R);e0=ce[R]/p;return I(0.,to-DF)/e0,to,h0,e0,en,e_,(to/e0)/gv(Bd,R,p)
	def es(st,bi=0):
		rg_,pk,mn,mx,er,ex,av,lm,mm_=[],[],9.,0.,0,0,0.,{},0.
		for R,nb,nl in st:
			vs,ao,hs,eh=[],[],0.,0.
			for ki in A(nl):v,_,h0,e0,en,e_,a_=r1(sa[bi%D(sa)],R,nb,'f'if ki%2==0 else'g');bi+=1;vs.append(v);pk.append(v);hs+=h0;eh+=e0;er+=e_;ex+=en;ao.append(a_);av=I(av,a_)
			m=E(vs)/nl;mm_=I(mm_,m);s2=sq(E((x-m)**2 for x in vs)/(nl-1)/nl)if nl>1 else 0.;hd=hs/eh;mn=min(mn,hd);mx=I(mx,hd);lm[(R,nb)]=(m,s2*s2);rg_.append(dict(R=R,b=nb,n=nl,h_over_eh=rn(hd,4),mean=rn(m,2),se=rn(s2,2),ub2_95=cl((m+2.*s2)*100.)/100.,ub3=cl((m+3.*s2)*100.)/100.,max=rn(I(vs),2),act_over_vol_max=rn(I(ao),3)))
		mu=E(pk)/D(pk);s2=sq(E((x-mu)**2 for x in pk)/(D(pk)-1)/D(pk));return rg_,pk,mu,s2,cl((mu+3.*s2)*100.)/100.,mm_,mn,mx,er,ex,av,lm,bi
	po=15450000+DF<=DESC.PAIR_SETUP;lo=8.272<=LF;so=D(sa)==20 and I(sb)<=175;mk=lambda ok,er,ex,pk,mu,s2,u3,mr,av,mn,mx,rg_,**kw:dict(ok=ok,which=which,seed=seed,sieve_hit_budget=SH,dfs_fixed_ir=int(DF),pair_setup_budget=int(DESC.PAIR_SETUP),sq_count=D(sa),sq_max_bits=I(sb),ideal_root_errs=ie,u40_or_m_errs=er,exact_nodes_total=ex,peak_lattices=D(pk),peak_pooled_mean=rn(mu,2),peak_pooled_se=rn(s2,2),peak_pooled_ub3=u3,max_regime_mean=rn(mr,2),max_act_over_vol=rn(av,3),hit_density_min_max=[rn(mn,4),rn(mx,4)],regimes=rg_,seconds=rn(time.time()-t0,3),**kw)
	def mtr(bi,hi_,lm=None,dn=0):
		bp={}
		for nb in A(25,hi_):
			bp[nb]=[]
			for ki in A(2):Bq=sa[bi%D(sa)];bi+=1;p,s_,rp=nx(nb,'f'if ki%2==0 else'g');Br=rl(pb(Bq,p,s_,rp)[0]);Bd,_=K([[sp(Br[i],Br[x])for x in A(12)]for i in A(12)]);bp[nb].append((p,Bd))
		rs=[];gm_=hm_=0.
		for R in(35,45,58,68,80,95,104):
			_,p1,_,_,_=FD.desc_b1_6d6d_cost(R,59.,ce[R],SH,DESC.SCAN,DESC.ZERO,DESC.BOUND_CELL_Q2_ON,24.,M.C_LIST_B1,M.C_B1C_ROW,M.C_HIT_LO,DESC.DA);bh=I(nb for nb in A(p1+1,hi_)if R/2.**((nb-.5)/12.)>=3.65)if dn else 59;Wt=lg(bh/p1);gs=gv_=hs_=hv_=0.
			for nb in A(p1+1,bh+1):
				wb=lg(nb/(nb-1.))/Wt;vs=[I(0.,gv(Bd,R,p)-DF/(ce[R]/p))for p,Bd in bp[nb]];mg=E(vs)/2.;vg=E((x-mg)**2 for x in vs)/2.;gs+=wb*mg;gv_+=wb*wb*vg
				if not dn:mh,vh=lm.get((R,nb),(mg,vg));hs_+=wb*mh;hv_+=wb*wb*vh
			gu=cl((gs+3.*sq(gv_))*100.)/100.;gm_=I(gm_,gu)
			if dn:rs.append(dict(R=R,p1=p1,b_hi=bh,dense_geom_mean=rn(gs,2),dense_geom_ub3=gu))
			else:hu=cl((hs_+3.*sq(hv_))*100.)/100.;hm_=I(hm_,hu);rs.append(dict(R=R,p1=p1,geom_mean=rn(gs,2),geom_ub3=gu,hybrid_mean=rn(hs_,2),hybrid_ub3=hu))
		return gm_,hm_,rs
	if which in('peak','hi','dense'):
		st=((35,41,2),(35,42,4),(45,46,4),(58,50,2),(58,51,4))if which=='peak'else((68,53,4),(68,54,4),(80,56,4),(104,59,2))if which=='hi'else((45,44,3),(68,51,3));rg_,pk,mu,s2,u3,mr,mn,mx,er,ex,av,_,bi=es(st);u2=cl((mu+2.*s2)*100.)/100.;kw={}
		if which=='dense':
			for r_ in rg_:r_['rho']=rn(r_['R']/2.**((r_['b']-.5)/12.),2)
			dm_,_,dr_=mtr(bi,56,None,1);kw=dict(peak_pooled_ub2_95=u2,max_dense_geom_ub3=dm_,dense_mertens_by_R=dr_);ok=bool(po and lo and so and ie==0 and er==0 and mr<=SH and u2<=SH and dm_<=SH and av<.9 and .99<=mn and mx<=1.01)
		else:ok=bool(po and lo and so and ie==0 and er==0 and mr<=SH and u3<=SH and av<.9 and .99<=mn and mx<=1.01)
		return mk(ok,er,ex,pk,mu,s2,u3,mr,av,mn,mx,rg_,**kw)
	ms=pe_=rf_=se_=ae_=bx=0;om=-1.;gp=lambda v:next((x>0 for x in v if x),True)
	def bo(b6):
		if not any(b6):return 0
		p=gp(b6);c=b6 if p else P(-x for x in b6);return((1+E((x+104)*(210**i)for i,x in enumerate(c)))<<1)|(0 if p else 1)
	def ed(u):
		ua,ub=P(u[:6]),P(u[6:]);ob=bo(ub)
		if not any(ua):return(ua,ob>>1 if ob>=2 else 0)
		if gp(ua):return(ua,0 if ob<2 else ob)
		o2=ob^1;return(P(-x for x in ua),0 if o2<2 else o2)
	for i,(R,nb)in enumerate(((4,26),(5,18),(6,22),(7,24),(8,27))):
		Bq=sa[i];p,s_,rp=nx(nb,'f'if i%2==0 else'g');Bp,hp=pb(Bq,p,s_,rp);Br=rl(Bp);_,h0,en,e_,pt,Gm,_=df(Br,R,True);se_+=e_;bx+=en;rf=G(O(v)for v in b(Gm,R*R)if any(v));gt=G(O(v)for v in pt);ms+=D(rf-gt);rf_+=D(rf)
		for v in pt:
			uv=[E(v[a]*Br[a][c]for a in A(12))for c in A(12)];ab=[E(uv[a]*Bq[a][c]for a in A(12))for c in A(12)]
			if sp(ab,hp)%p:pe_+=1
			if ed(uv)!=ed([-x for x in uv]):ae_+=1
			om=I(om,sp(uv,uv)/(R*R)-1.)
	rg_,pk,mp,sp_,u3,mr,mn,mx,er,ex,av,lm,bi=es(((35,43,4),(58,52,4),(80,57,4)));er+=se_;ex+=bx;sr=[];sm_=0.;e59=0
	for R,nb,nl in((25,59,4),(35,59,6),(35,46,2),(58,54,2),(80,59,2)):
		vs,xr,mi=[],0,0.
		for ki in A(nl):v,to,_,_,en,e_,_=r1(sa[bi%D(sa)],R,nb,'f'if ki%2==0 else'g');bi+=1;vs.append(v);er+=e_;xr+=en;ex+=en;mi=I(mi,to)
		m=E(vs)/nl;s2=sq(E((x-m)**2 for x in vs)/(nl-1)/nl)if nl>1 else 0.;sm_=I(sm_,m)
		if nb==59 and R<=35:e59+=xr
		if R>=35:lm[(R,nb)]=(m,s2*s2)
		sr.append(dict(R=R,b=nb,n=nl,exact_nodes=xr,max_tot_ir=int(mi),mean=rn(m,2)))
	import boot_dp as BD;c5=BD.ctx(5);H_,N_,e_,V_,f_,g_,P_=16.,47.5,91,13,96,2,74.;h_=(N_-H_)/f_;xe=H_+g_*h_;nA=H_+e_*h_;gt_=[(H_+DESC.BOOT_KM1*h_,rn(DESC.BOOT_TAU15/1320.*P_,2)),(H_+DESC.BOOT_KM*h_,rn(DESC.BOOT_TAU2/1320.*P_,2))];s14=M._primes_upto(1<<14);rb=random.Random(20261211+(seed%997));bc=[]
	for _ in A(800):
		B0=BD.lattice_e(c5,rb.randrange(1,c5['r']))[0]
		if I(abs(x)for x in B0[:6]).bit_length()>=128 or I(abs(x)for x in B0[6:]).bit_length()>=160:continue
		Ng=BD.ng(c5,B0)
		if not Ng or not M.is_ideal_primitive_oh(B0[:6],B0[6:]):continue
		rm,fc=Ng,[]
		for z_ in s14:
			if z_*z_>rm:break
			while rm%z_==0:fc.append(z_);rm//=z_
		of,r_=BD._fs(rm,int(2.**N_))if rm>1 else(True,[])
		if not of:continue
		fc+=r_
		if any(x>2.**N_ for x in fc)or H.prod(x for x in fc if x>2.**xe)>2.**P_ or any(H.prod(x for x in fc if x>2.**a)>2.**b_ for a,b_ in gt_)or E(1 for x in fc if 2.**H_<x<=2.**nA)>V_ or E(1 for x in fc if 2.**nA<x<=2.**N_)>1:continue
		for q in sorted(G(fc),reverse=True):
			if q.bit_length()<22:continue
			for s in Y(q):
				a0,b0=V2.DY(B0[:6],s,q),V2.DY(B0[6:],s,q)
				if a0 and b0:
					rr=a0*pow(b0,-1,q)%q
					if((6*ev(WC,s,q)+2)*rr*rr+1)%q==0:bc.append((q.bit_length(),sqr(q,s,rr)));break
			if D(bc)>=4:break
		if D(bc)>=4:break
	bv,cv,dv=[],[],[]
	for i,(qb,Bq)in enumerate(bc):
		sd='f'if i%2==0 else'g';v,_,_,_,en,e_,_=r1(Bq,58,52,sd,5);bv.append(v);er+=e_;ex+=en;qc,sc,rc=nx(qb,'g',5);v2,_,_,_,e2,e3,_=r1(sqr(qc,sc,rc),58,52,sd,5);cv.append(v2);er+=e3;ex+=e2
	dq=[(rw[k],rw[k+1])for rw in wt['deg8_campaign']['live_d2']for k in(1,4)]
	for i,(cd,cq)in enumerate(dq):fd=ir(cq,'g'if cd==0 else'f',5)[0];v,_,_,_,en,e_,_=r1(sqr(cq,fd[0],fd[1]),58,52,'f'if i%2==0 else'g',5);dv.append(v);er+=e_;ex+=en
	bm=E(bv)/I(1,D(bv));cm=E(cv)/I(1,D(cv));dm=E(dv)/I(1,D(dv));gm_,hm_,mr_=mtr(bi,60,lm,0)
	ok=bool(ms==0 and pe_==0 and ae_==0 and ie==0 and er==0 and om<=.0024 and bx>0 and e59>0 and po and lo and so and mr<=SH and u3<=SH and av<.9 and gm_<=SH and hm_<=SH and sm_<=10. and D(bc)==4 and bm<=SH and dm<=SH and .99<=mn and mx<=1.01)
	return mk(ok,er,ex,pk,mp,sp_,u3,mr,av,mn,mx,rg_,lll_stages=13,lll_delta='23/25',pair_setup_wc_ir=15450000,pair_setup_ok=po,leaf_ir=LF,leaf_emit9_drain_neg_ir=8.272,small_ball_ref_pts=rf_,small_ball_exact_nodes=bx,exact_nodes_59b=e59,missed_true_hits=ms,pullback_equiv_errs=pe_,antipodal_canon_errs=ae_,small_ball_max_over=rn(om,6),max_mertens_geom_ub3=gm_,max_mertens_hybrid_ub3=hm_,max_sparse_mean=rn(sm_,2),u5_post_sel_boot_bits=[x[0]for x in bc],u5_post_sel_boot_mean=rn(bm,2),u5_post_sel_ctrl_mean=rn(cm,2),u5_post_sel_boot_over_ctrl=rn(bm/I(1e-9,cm),3),u5_post_sel_d2_primes=[x[1]for x in dq],u5_post_sel_d2_mean=rn(dm,2),mertens_band2_by_R=mr_,sparse_regimes=sr)
