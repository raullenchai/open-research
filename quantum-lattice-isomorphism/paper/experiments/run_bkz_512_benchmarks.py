#!/usr/bin/env python3
"""Reproducible public-Gram LIP and Goldstein–Mayer BKZ experiments.

All writes are local to this directory. GMP Bareiss/inversion and a 1024-bit
Cholesky accelerator are in bkz_exact_helper.cpp; mpmath (250 digits) checks
Cholesky residuals, evaluates GS lengths, dual identities and all bit metrics.
No secret basis is passed to blind_reduce(). Checkpoints retain certificates.
"""
import ast
import hashlib
import json
import math
import os
from pathlib import Path
import random
import re
import shutil
import statistics
import subprocess
import time
from fractions import Fraction
import mpmath as mp
import numpy as np
import sympy as sp
from sympy.matrices.normalforms import hermite_normal_form

mp.mp.dps = 250
HERE = Path(__file__).resolve().parent
OUTPUT = HERE / 'bkz_512_results.json'
HELPER = HERE / 'bkz_exact_helper'
FPLLL = shutil.which('fplll')
STRATEGY = None

def require(ok, message):
    if not ok:
        raise RuntimeError(message)

def eye(n):
    return np.eye(n, dtype=object)

def serial(a):
    return [[int(x) if isinstance(x, (int, np.integer)) else str(x) for x in r] for r in a]

def native(mode, a, right=None):
    payload = str(len(a))+'\n'+'\n'.join(' '.join(map(str, r)) for r in a)+'\n'
    if right is not None: payload += '\n'.join(' '.join(map(str,r)) for r in right)+'\n'
    run = subprocess.run([str(HELPER), mode], input=payload, text=True, capture_output=True, check=True, cwd=HERE)
    return run.stdout

def det(a):
    return int(native('det', a))

def inv(a):
    return np.array([[Fraction(x) for x in row.split()] for row in native('inv', a).splitlines()], dtype=object)

def integral(a):
    require(all(Fraction(x).denominator == 1 for x in a.flat), 'nonintegral matrix')
    return np.array([[int(x) for x in r] for r in a], dtype=object)

def mf(x):
    f = Fraction(x)
    return mp.mpf(f.numerator)/f.denominator

def chol(a):
    l = [[mp.mpf(x) for x in row.split()] for row in native('chol', a).splitlines()]
    n = len(a)
    # Independent high-precision mpmath residual checks, including every diagonal.
    worst = mp.mpf(0)
    for i in range(n):
        for j in sorted({i, 0, i//2}):
            want = mf(a[i,j])
            got = mp.fsum(l[i][k]*l[j][k] for k in range(j+1))
            worst = max(worst, abs(got-want)/max(1,abs(want)))
    require(worst < mp.mpf('1e-180'), 'Cholesky residual precision failure')
    return l

def gs(a):
    l = chol(a)
    return [l[i][i] for i in range(len(a))]

def bits(x):
    return mp.log(x, 2)

def ceil_stable(x):
    near = mp.nint(x)
    return int(near if abs(x-near)<mp.mpf('1e-90') else mp.ceil(x))

def modulus(a, b=None):
    return ceil_stable(3+bits(max(a)*(max(b) if b is not None else 1/min(a))))

def dual_check(h, a, include_unreversed=False, inverse_gram=None):
    hi = inv(h) if inverse_gram is None else inverse_gram
    # Independent GS of exact reversed inverse Gram, not a reversed list of a.
    ar = gs(hi[::-1,::-1])
    err = max(abs(bits(x*y)) for x,y in zip(ar,a[::-1]))
    require(err < mp.mpf('1e-30'), 'reversed dual QR failure')
    out = dict(reversed_dual_err_bits=float(err), reversed_dual_display_bits='0.00',
               reversed_dual_gs=[mp.nstr(x,60) for x in ar])
    if include_unreversed:
        au = gs(hi)
        out['unreversed_seysen_defect_bits'] = float(max(abs(bits(x*y)) for x,y in zip(au,a)))
        out['unreversed_max_norm_loss_bits'] = float(bits(max(au)*min(a)))
    return out

def reduce_rows(b, beta=0, transform=False):
    args = ['-a','lll','-d','0.99'] if not beta else ['-a','bkz','-b',str(beta),'-s',str(STRATEGY),'-bkzautoabort']
    if beta==60: args += ['-bkzmaxtime','25']
    if beta and transform: args += ['-bkzmaxloops','2','-f','mpfr','-p','512']
    args += ['-of','u' if transform else 'b']
    payload = '[\n'+'\n'.join('['+' '.join(map(str,r))+']' for r in b)+'\n]\n'
    start=time.perf_counter()
    print(f'    fplll {len(b)} beta={beta} transform={transform} start',flush=True)
    proc=subprocess.run([FPLLL]+args,input=payload,text=True,capture_output=True,cwd=HERE)
    require(proc.returncode in (0,8) or (beta==60 and proc.returncode==7), 'fplll failed: '+str(proc.returncode))
    rows = re.findall(r'\[([^\[\]]+)\]',proc.stdout)
    result=np.array([[int(x) for x in row.split()] for row in rows],dtype=object)
    require(result.shape==b.shape,'fplll output dimensions')
    return result, dict(algorithm='LLL' if not beta else f'BKZ-{beta}', returncode=proc.returncode,
                       runtime_sec=round(time.perf_counter()-start,6),
                       delta=0.99, floating_precision_bits=512 if beta and transform else None, autoabort=bool(beta), max_loops=2 if beta and transform else None, time_limit_sec=25 if beta==60 else None,
                       stdout_sha256=hashlib.sha256(proc.stdout.encode()).hexdigest(),
                       stderr=proc.stderr.replace(str(STRATEGY),'default.json').replace(str(FPLLL),'fplll'))

def block_size_reduce(q):
    """Public-only exact block size reduction; every accepted step lowers trace."""
    n=len(q);p=n//2;h=q.copy();w=eye(n);steps=[]
    for iteration in range(12):
        candidates=[]
        for swap in (False,True):
            order=list(range(p,n))+list(range(p)) if swap else list(range(n))
            hp=h[np.ix_(order,order)]
            f=np.array([[int(x) for x in r.split()] for r in native('roundsolve',hp[:p,:p],hp[:p,p:]).splitlines()],dtype=object)
            t=eye(n);t[:p,p:]=-f
            # Algebraic block formulas avoid multiplying dense zero blocks.
            a=hp[:p,:p];c=hp[:p,p:];d=hp[p:,p:]
            af=a@f;cross=c-af
            last=d-f.T@c-c.T@f+f.T@af
            new=np.block([[a,cross],[cross.T,last]])
            if sum(new.diagonal())<sum(h.diagonal()):
                permutation=eye(n)[:,order]
                candidates.append((sum(new.diagonal()),new,permutation@t,swap,f))
        if not candidates: break
        _,h,t,swap,f=min(candidates,key=lambda x:x[0]);w=w@t
        steps.append(dict(iteration=iteration,swap_blocks=swap,rounded_shear=serial(f),trace=str(sum(h.diagonal()))))
        print(f'    public block reduction {iteration}: max entry bits={max(abs(int(x)).bit_length() for x in h.flat)}',flush=True)
    require(abs(det(w))==1 and np.array_equal(w.T@q@w,h),'block reduction certificate')
    return w,h,steps


def blind_reduce(q, floor, block_warmup=False):
    """Only public Q and a reference floor enter this function."""
    n=len(q); w=eye(n); h=q.copy(); stages=[]
    block_steps=[]
    if block_warmup: w,h,block_steps=block_size_reduce(q)
    for beta in (0,20,40,60):
        l=chol(h)
        p=max(abs(int(x)).bit_length() for x in h.flat)+160
        scale=mp.mpf(2)**p
        embedding=np.array([[int(mp.nint(x*scale)) for x in r] for r in l],dtype=object)
        t,info=reduce_rows(embedding,beta,True)
        dt=det(t); require(abs(dt)==1,'nonunimodular fplll transform')
        w=w@t.T; h=t@h@t.T
        a=gs(h)
        info.update(det_transform=dt,embedding_scale_bits=p,kappa_spread=modulus(a))
        stages.append(info)
        if modulus(a,a)<=floor: break
    dw=det(w);require(abs(dw)==1,'combined W nonunimodular')
    require(np.array_equal(h,w.T@q@w),'public congruence failed')
    return w,h,a,dict(stages=stages,det_W=dw,public_block_steps=block_steps)

def e8():
    g=2*eye(8);v=1
    for length in (2,4,1):
        previous=0
        for _ in range(length):g[previous,v]=g[v,previous]=-1;previous=v;v+=1
    require(det(g)==1,'E8 determinant');return g

def bw16():
    rm=[[1]*16]+[[(x>>i)&1 for x in range(16)] for i in range(4)]
    rm += [[((x>>i)&1)*((x>>j)&1) for x in range(16)] for i in range(4) for j in range(i+1,4)]
    gen=sp.Matrix([[1]*16]+[[2*x for x in r] for r in rm]+(4*sp.eye(16)).tolist()).T
    b=hermite_normal_form(gen)/2
    g=np.array((b.T*b).tolist(),dtype=object);g=integral(g)
    require(det(g)==256,'BW determinant')
    gi=inv(g);require(math.lcm(*(x.denominator for x in gi.flat))==2,'BW alpha')
    words=[0]
    for r in rm:
        mask=sum(v<<i for i,v in enumerate(r));words += [w^mask for w in words]
    require(len(set(words))==2048 and min(w.bit_count() for w in words if w)==4,'RM minimum distance')
    witness=b.inv()*sp.Matrix([2]+[0]*15)
    require(all(x.q==1 for x in witness) and (witness.T*sp.Matrix(g.tolist())*witness)[0]==4,'BW min witness')
    return g

def scramble(g,seed):
    n=len(g);rng=random.Random(seed);u=eye(n);ops=[]
    # Eighty alternating shears produce the requested skew; remaining shears mix coordinates.
    for step in range(3*n):
        i,j=(step%2,1-step%2) if step<80 else rng.sample(range(n),2)
        c=rng.choice((-1,1))*rng.randint(1,4)
        u[:,j]+=c*u[:,i];ops.append([i,j,c])
    require(det(u)==1,'secret shear determinant')
    return u.T@g@u,dict(shear_operations=ops)

def module(p,seed):
    require(sp.isprime(p) and sp.isprime((p-1)//2),'not safe prime')
    rng=random.Random(seed);b=eye(2*p);polys=[]
    for step in range(4):
        f=[rng.randint(-3,3) for _ in range(p)]
        f[rng.randrange(p)] += rng.choice((-64,64))
        polys.append(f)
        c=np.array([[f[(i-j)%p] for j in range(p)] for i in range(p)],dtype=object)
        if step%2==0:b[:,p:]+=b[:,:p]@c
        else:b[:,:p]+=b[:,p:]@c
    rev=np.array([[int((i+j)%p==0) for j in range(p)] for i in range(p)],dtype=object)
    j=np.zeros((2*p,2*p),dtype=object);j[:p,p:]=rev;j[p:,:p]=-rev
    q=b.T@b
    require(det(b)==1,'module determinant')
    # J is a signed permutation, so multiply QJ without cubic zero work.
    perm=list(p+(-i)%p for i in range(p))+list((-i)%p for i in range(p))
    signs=np.array([1]*p+[-1]*p,dtype=object)
    qj=q[:,perm]*(-signs)[None,:]
    require(np.array_equal(qj@q.T,j),'exact symplectic identity')
    # det(Q)=det(B)^2 exactly because Q=B^T B, with det(B) checked above.
    return q,dict(shear_polynomials=polys,det_B=1,det_Q=1,exact_symplectic_identity=True)

def track1(family,n,seed,g=None,p=None):
    start=time.perf_counter();alpha=2 if family=='BW16' else 1
    q,construction=module(p,seed) if p else scramble(g,seed)
    print('    public Q constructed and verified',flush=True)
    dq=construction['det_Q'] if p else det(q);require(dq==(256**(n//16) if alpha==2 else 1),'public determinant')
    raw=gs(q)
    public_inverse=None
    if p:
        perm=list(p+(-i)%p for i in range(p))+list((-i)%p for i in range(p))
        signs=np.array([1]*p+[-1]*p,dtype=object)
        public_inverse=q[np.ix_(perm,perm)]*signs[:,None]*signs[None,:]
    raw_check=dual_check(q,raw,True,public_inverse)
    print('    raw GS and dual verified',flush=True)
    w,h,a,stats=blind_reduce(q,{'Z':3,'E8':4,'BW16':5,'module':3}[family],block_warmup=bool(p))
    dual=dual_check(h,a,True)
    row=dict(family=family,dimension=n,seed=seed,p=p,alpha=alpha,det_Q=str(dq),
             max_Q_entry_bits=max(abs(int(x)).bit_length() for x in q.flat),
             kappa_raw=modulus(raw),raw_duality=raw_check,preconditioning=stats,
             public_Q=serial(q),W1=serial(w),Q_pre=serial(h),construction=construction,
             raw_gs=[mp.nstr(x,60) for x in raw],pre_gs=[mp.nstr(x,60) for x in a],**dual)
    if alpha==1:
        row['kappa_pre']=modulus(a,a)
        row['dual_frame_rule']='primal reuse b=W1; scaled bprime=2^(-kappa) W1; integral unimodular Q'
    else:
        qi=inv(q);qp=integral(alpha*qi)
        require(np.array_equal(q@qp,alpha*eye(n)),'integer Qprime identity')
        w2,h2,a2,stats2=blind_reduce(qp,5)
        transported=qi@w2
        ht=transported.T@q@transported
        require(np.array_equal(alpha*ht,h2),'exact Theorem 4 transport')
        at=gs(ht)
        err=max(abs(bits(x*mp.sqrt(alpha)/y)) for x,y in zip(at,a2))
        require(err<mp.mpf('1e-30'),'Theorem 4 numerical transport')
        row.update(kappa_pre=modulus(a,at),W2=serial(w2),dual_preconditioning=stats2,
                   theorem4_exact_transport=True,theorem4_transport_err_bits=float(err),theorem4_display_bits='0.00')
    row['delta_kappa']=row['kappa_raw']-row['kappa_pre'];row['runtime_sec']=round(time.perf_counter()-start,6)
    return row

def theory(n):
    h_gsa=mp.mpf(n-1)/59*bits((60/(2*mp.pi*mp.e))*(60*mp.pi)**(mp.mpf(1)/60))
    h_wc=mp.mpf(n-1)/59*bits(2/mp.pi*mp.gamma(32)**(mp.mpf(2)/60))
    return dict(h_GSA=float(h_gsa),kappa_GSA=ceil_stable(3+h_gsa),h_WC=float(h_wc),kappa_WC=ceil_stable(3+h_wc))

def track2(n,seed):
    start=time.perf_counter();rng=random.Random(100000*n+seed)
    # The explicit 240-bit-prime option in the benchmark specification.
    P=int(sp.nextprime(2**240+seed*10007+n))
    b=eye(n);b[0,0]=P
    cs=[rng.randrange(1,P) for _ in range(1,n)]
    for i,c in enumerate(cs,1):b[i,0]=c
    row=dict(dimension=n,seed=seed,P=str(P),P_bits=P.bit_length(),hnf_first_column=[str(P)]+list(map(str,cs)),stages=[],theory_beta60=theory(n))
    norm=mp.root(mp.mpf(P),n)
    for beta in (0,20,40,60):
        b,info=reduce_rows(b,beta)
        db=det(b);require(abs(db)==P,'GM determinant preservation')
        # Membership plus equal determinant proves equality with the input HNF lattice.
        require(all((int(r[0])-sum(int(r[i])*cs[i-1] for i in range(1,n)))%P==0 for r in b),'GM lattice membership')
        gram=b@b.T;a=gs(gram);an=[x/norm for x in a]
        volume_err=abs(mp.fsum(bits(x) for x in an));require(volume_err<mp.mpf('1e-25'),'normalized covolume')
        h=bits(max(an)/min(an));checks=dual_check(gram,a)
        info.update(det_basis=str(db),exact_lattice_membership=True,unit_log2_volume_error=float(volume_err),
                    h_emp=float(h),kappa_emp=ceil_stable(3+h),normalized_gs=[mp.nstr(x,60) for x in an],basis=serial(b),**checks)
        row['stages'].append(info)
        print(f"  GM m={n} seed={seed} {info['algorithm']}: h={float(h):.4f}, k={info['kappa_emp']}",flush=True)
    last=row['stages'][-1];t=row['theory_beta60']
    row['wc_holds']=last['h_emp']<t['h_WC'] and last['kappa_emp']<=t['kappa_WC']
    require(row['wc_holds'],'empirical BKZ60 exceeds WC curve')
    row['runtime_sec']=round(time.perf_counter()-start,6);return row

def save(result):
    data=json.dumps(result,indent=2,allow_nan=False)+'\n'
    require(not re.search(r'/(?:Users|tmp|private|opt|home|var)/',data),'absolute path in JSON')
    tmp=HERE/'bkz_512_results.pending.json';tmp.write_text(data);tmp.replace(OUTPUT)

def summary(result):
    print('\nTrack 1: family m raw pre saved unrev_bits rev_bits seconds')
    for r in result['track1']:print(f"{r['family']:7s} {r['dimension']:3d} {r['kappa_raw']:3d} {r['kappa_pre']:3d} {r['delta_kappa']:4d} {r['unreversed_seysen_defect_bits']:.4f} {r['reversed_dual_err_bits']:.2f} {r['runtime_sec']:.1f}")
    print('\nTrack 2 BKZ-60 (three seeds): m mean_h min_h max_h mean_k min_k max_k GSA_k WC_k')
    for r in result.get('track2_summary',[]):print(r['dimension'],*(r[k] for k in ('h_mean','h_min','h_max','kappa_mean','kappa_min','kappa_max','kappa_GSA','kappa_WC')))

def ensure_helper():
    source=HERE/'bkz_exact_helper.cpp'
    if HELPER.exists() and HELPER.stat().st_mtime >= source.stat().st_mtime:
        return
    compiler=shutil.which('clang++') or shutil.which('c++')
    require(compiler is not None,'C++ compiler required for GMP helper')
    prefix=Path(FPLLL).parent.parent
    env=dict(os.environ,TMPDIR=str(HERE),CLANG_MODULE_CACHE_PATH=str(HERE/'_clang_cache'))
    subprocess.run([compiler,'-O3','-std=c++17','-I'+str(prefix/'include'),
                    '-L'+str(prefix/'lib'),str(source),'-lgmpxx','-lgmp','-o',str(HELPER)],
                   check=True,cwd=HERE,env=env)


def main():
    global STRATEGY
    require(FPLLL is not None,'fplll missing')
    STRATEGY=Path(FPLLL).resolve().parent.parent/'share'/'fplll'/'strategies'/'default.json'
    require(STRATEGY.is_file(),'official strategies missing')
    ensure_helper()
    require(not any(isinstance(x,ast.Assert) for x in ast.walk(ast.parse(Path(__file__).read_text()))),'bare assert')
    start=time.perf_counter()
    if OUTPUT.exists():
        result=json.loads(OUTPUT.read_text());require(result['schema_version']==1,'checkpoint schema')
    else:
        result=dict(schema_version=1,status='running',arithmetic=dict(mpmath_dps=250,native_cholesky_bits=1024,determinants='exact GMP Bareiss',inverses='exact GMP rationals'),
                    fplll=dict(version='5.5.0',strategy='share/fplll/strategies/default.json',strategy_sha256=hashlib.sha256(STRATEGY.read_bytes()).hexdigest()),
                    notes=['Columns for Track 1; rows for Track 2.',
                           'Track 1 skew uses 80 alternating random small shears then random mixing, totaling 3m.',
                           'Unreversed Seysen defect is max_i abs(log2(a_i a_dual_i)); it can be zero.',
                           'Primal reuse modulus uses max(a)^2 for alpha=1; raw modulus uses GS spread.',
                           'GMP 1024-bit Cholesky is checked and evaluated with 250-digit mpmath.',
                           'BKZ60 is time-limited; an empirical inequality does not certify the hypotheses of Theorem 3.',
                           'GM determinant is P; covolume before normalization is P and normalization factor is P^(-1/m).'],track1=[],track2=[])
    base_e=e8();base_bw=bw16()
    cases=[('Z',n,None) for n in (128,256,384,512)]+[('E8',n,None) for n in (64,128,256)]+[('BW16',n,None) for n in (64,128,256)]+[('module',2*p,p) for p in (47,107,167,227)]
    for index,(family,n,p) in enumerate(cases):
        if index<len(result['track1']):continue
        print(f'Start Track1 {family} m={n}',flush=True)
        g=eye(n) if family in ('Z','module') else np.kron(eye(n//(8 if family=='E8' else 16)),base_e if family=='E8' else base_bw)
        r=track1(family,n,1701+index,g,p)
        result['track1'].append(r);save(result)
        print(f"Verified {family} m={n}: {r['kappa_raw']} -> {r['kappa_pre']}; {r['runtime_sec']:.1f}s",flush=True)
    for n in (128,192,256,320,384,512):
        for seed in (1,2,3):
            if any(r['dimension']==n and r['seed']==seed for r in result['track2']):continue
            print(f'Start Track2 m={n} seed={seed}',flush=True)
            shard=HERE/f'bkz_track2_{n}_{seed}.json'
            row=json.loads(shard.read_text()) if shard.exists() else track2(n,seed)
            result['track2'].append(row);save(result)
    result['track2_summary']=[]
    for n in (128,192,256,320,384,512):
        rows=[r['stages'][-1] for r in result['track2'] if r['dimension']==n]
        h=[r['h_emp'] for r in rows];k=[r['kappa_emp'] for r in rows]
        result['track2_summary'].append(dict(dimension=n,h_mean=statistics.mean(h),h_min=min(h),h_max=max(h),kappa_mean=statistics.mean(k),kappa_min=min(k),kappa_max=max(k),**theory(n)))
    require(len(result['track1'])==14 and len(result['track2'])==18,'incomplete coverage')
    # Verify the serialized decimal certificates as well as full-precision values.
    for row in result['track2']:
        norm=mp.root(mp.mpf(row['P']),row['dimension'])
        for stage in row['stages']:
            a=[mp.mpf(x) for x in stage['normalized_gs']]
            stage['normalized_reversed_dual_gs']=[mp.nstr(mp.mpf(x)*norm,60) for x in stage['reversed_dual_gs']]
            ar=[mp.mpf(x) for x in stage['normalized_reversed_dual_gs']]
            error=max(abs(bits(x*y)) for x,y in zip(a[::-1],ar))
            volume=abs(mp.fsum(bits(x) for x in a))
            require(error<mp.mpf('1e-30') and volume<mp.mpf('1e-25'),'serialized GS certificates')
            stage['serialized_reversed_dual_err_bits']=float(error)
            stage['serialized_unit_log2_volume_error']=float(volume)
    result['stage_summary']=[]
    for n in (128,192,256,320,384,512):
        for index,name in enumerate(('LLL','BKZ-20','BKZ-40','BKZ-60')):
            rows=[r['stages'][index] for r in result['track2'] if r['dimension']==n]
            h=[r['h_emp'] for r in rows];k=[r['kappa_emp'] for r in rows]
            result['stage_summary'].append(dict(dimension=n,stage=name,h_mean=statistics.mean(h),h_min=min(h),h_max=max(h),kappa_mean=statistics.mean(k),kappa_min=min(k),kappa_max=max(k)))
    result['parameters']=dict(c=8,reference_beta=60,track2_seeds=[1,2,3],track2_prime_rule='nextprime(2**240 + seed*10007 + m)',lll_delta='0.99',bkz60_time_limit_sec=25)
    result['source_sha256']={name:hashlib.sha256((HERE/name).read_bytes()).hexdigest() for name in ('run_bkz_512_benchmarks.py','bkz_exact_helper.cpp')}
    result['verification_summary']=dict(track1_instances=14,track2_instances=18,track2_stages=72,
        wc_pass_count=sum(r['wc_holds'] for r in result['track2']),
        max_track1_dual_error_bits=max(max(r['reversed_dual_err_bits'],r['raw_duality']['reversed_dual_err_bits']) for r in result['track1']),
        exact_BW_transport_pass_count=sum(r.get('theorem4_exact_transport',False) for r in result['track1']),
        max_track2_dual_error_bits=max(s['reversed_dual_err_bits'] for r in result['track2'] for s in r['stages']),
        max_unit_log2_volume_error=max(s['unit_log2_volume_error'] for r in result['track2'] for s in r['stages']))
    result['notes'] += [x for x in ['fplll status 7 is accepted only with the explicit BKZ60 time limit; statuses 0 and 8 are also accepted. All accepted matrices are algebraically verified.',
        'Zero unreversed defect on an orthogonal recovered basis is expected; raw skewed defects are retained separately.',
        'Module construction uses the existing empirical benchmark construction: four alternating random ring shears with coefficients in [-3,3] and a signed 64 monomial spike.',
        'Public-Q reduction uses LLL delta=0.99; Track 1 BKZ stages have a two-tour cap.',
        'Module cases first use public-only exact block size reduction, accepting only trace-decreasing integer shears; fplll subsequently reduces the Cholesky embedding.',
        'Track 2 reversed_dual_gs uses the unnormalized integer basis; normalized_reversed_dual_gs uses unit covolume.',
        'Runtime totals sum verified instance timings; timings are not controlled comparative performance measurements.'] if x not in result['notes']]
    result.update(status='complete',all_verified=True,total_runtime_sec=sum(r['runtime_sec'] for r in result['track1']+result['track2']),last_invocation_runtime_sec=time.perf_counter()-start)
    save(result);summary(result)

if __name__=='__main__':main()
