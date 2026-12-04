#!/usr/bin/env python3
"""
Standalone Blind Public-Q-Only Quantum Statevector Simulations (D4+D4, E8, and p=3).

Executes the reduced-dimension blind public-Q-only statevector validations reported in
Section 7.2 / Table 8 of "Quantum Cryptanalysis of Lattice Isomorphism":
  1. Module-LIP (p = 3, m = 6): 131,072 joint amplitudes -> exact associate recovery.
  2. D_4 (+) D_4 (det Q = 16, m = 8): 1,048,576 joint amplitudes -> noncentral K_2 split.
  3. E_8 (det Q = 1, m = 8): 1,048,576 joint amplitudes -> central {+-I} indecomposable control.

Includes static AST blindness verification confirming solve_from_public_Q has zero
references to secret bases or secret involutions.
"""
import ast
import itertools
import math
from array import array
from fractions import Fraction as F
from pathlib import Path


def require(ok, message):
    if not ok:
        raise RuntimeError(message)

def ident(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]

def tr(a):
    return list(map(list, zip(*a)))

def mm(a, b):
    return [[sum(x*y for x,y in zip(r,c)) for c in zip(*b)] for r in a]

def mv(a, v):
    return [sum(x*y for x,y in zip(r,v)) for r in a]

def add(a,b,sign=1):
    return [[x+sign*y for x,y in zip(r,s)] for r,s in zip(a,b)]

def mod(a,k):
    return [[x%k for x in r] for r in a]

def gram(q,rows):
    return mm(mm(rows,q),tr(rows))

def dot(q,u,v):
    return sum(x*y for x,y in zip(u,mv(q,v)))

def det(a):
    a = [list(map(F,r)) for r in a]
    val=F(1)
    for j in range(len(a)):
        p=next((i for i in range(j,len(a)) if a[i][j]),None)
        if p is None: return 0
        if p!=j: a[j],a[p]=a[p],a[j]; val=-val
        z=a[j][j]; val*=z
        for i in range(j+1,len(a)):
            f=a[i][j]/z
            a[i]=[x-f*y for x,y in zip(a[i],a[j])]
    require(val.denominator==1,'Integral determinant')
    return int(val)

def rref(A):
    A = [[F(x) for x in r] for r in A]
    pivots, i = [], 0
    for j in range(len(A[0])):
        p = next((p for p in range(i, len(A)) if A[p][j]), None)
        if p is None:
            continue
        A[i], A[p] = A[p], A[i]
        z = A[i][j]
        A[i] = [x/z for x in A[i]]
        for k in range(len(A)):
            if k != i:
                z = A[k][j]
                A[k] = [x-z*y for x, y in zip(A[k], A[i])]
        pivots.append(j)
        i += 1
        if i == len(A):
            break
    return A, pivots

def inverse(A):
    n = len(A)
    R, piv = rref([r+s for r, s in zip(A, ident(n))])
    require(piv == list(range(n)), 'Singular matrix')
    out = [r[n:] for r in R]
    require(all(x.denominator == 1 for r in out for x in r), 'Nonintegral inverse')
    return [[int(x) for x in r] for r in out]

def lattice_basis(rows):
    """Unimodular Euclidean row operations preserve the full generated Z-module."""
    A = [r[:] for r in rows]
    k = 0
    for j in range(len(A[0])):
        while True:
            candidates = [i for i in range(k, len(A)) if A[i][j]]
            if not candidates:
                break
            p = min(candidates, key=lambda i: abs(A[i][j]))
            A[k], A[p] = A[p], A[k]
            for i in range(k+1, len(A)):
                q = A[i][j]//A[k][j]
                A[i] = [x-q*y for x, y in zip(A[i], A[k])]
            if all(A[i][j] == 0 for i in range(k+1, len(A))):
                if A[k][j] < 0:
                    A[k] = [-x for x in A[k]]
                k += 1
                break
        if k == len(A):
            break
    require(all(not any(r) for r in A[k:]), 'Row lattice reduction failed')
    return A[:k]

def ldl(Q):
    n = len(Q)
    L = [[F(int(i == j)) for j in range(n)] for i in range(n)]
    D = []
    for i in range(n):
        D.append(F(Q[i][i])-sum(L[i][j]**2*D[j] for j in range(i)))
        require(D[i] > 0, 'Not positive definite')
        for k in range(i+1, n):
            L[k][i] = (Q[k][i]-sum(L[k][j]*L[i][j]*D[j] for j in range(i)))/D[i]
    require(mm(mm(L, [[D[i] if i == j else 0 for j in range(n)] for i in range(n)]), tr(L)) == Q,
            'LDL reconstruction')
    return L, D

def lll(rows, Q):
    A = [r[:] for r in rows]
    k = 1
    while k < len(A):
        L, D = ldl(gram(Q, A))
        for j in range(k-1, -1, -1):
            q = math.floor(L[k][j]+F(1, 2))
            if q:
                A[k] = [x-q*y for x, y in zip(A[k], A[j])]
                L, D = ldl(gram(Q, A))
        if D[k] >= (F(3, 4)-L[k][k-1]**2)*D[k-1]:
            k += 1
        else:
            A[k], A[k-1] = A[k-1], A[k]
            k = max(k-1, 1)
    return A

def enumerate_norm(q, bound, residue=None):
    """Exact integer-scaled LDL Fincke-Pohst; no floating pruning."""
    lower, diagonal = ldl(q)
    n=len(q)
    den=[math.lcm(*(lower[j][i].denominator for j in range(i,n))) for i in range(n)]
    coeff=[[int(lower[j][i]*den[i]) for j in range(n)] for i in range(n)]
    weights=[diagonal[i]/den[i]**2 for i in range(n)]
    scale=math.lcm(*(x.denominator for x in weights))
    weights=[int(x*scale) for x in weights]
    v=[0]*n
    def visit(i, remaining):
        if i<0:
            yield tuple(v), bound-remaining//scale
            return
        offset=sum(coeff[i][j]*v[j] for j in range(i+1,n))
        radius=math.isqrt(remaining//weights[i])
        lo=-((-(-radius-offset))//den[i])
        hi=(radius-offset)//den[i]
        step=1
        if residue is not None:
            lo+=(residue[i]-lo)%4; step=4
        for x in range(lo,hi+1,step):
            v[i]=x
            cost=weights[i]*(den[i]*x+offset)**2
            yield from visit(i-1,remaining-cost)
    yield from visit(n-1,bound*scale)

def lll_basis(q):
    rows=lll(ident(len(q)),q)
    require(abs(det(rows))==1,'LLL unimodular')
    return tr(rows),gram(q,rows)

def pack(a):
    return sum((x%2)<<i for i,x in enumerate(sum(a,[])))

def unpack(v,n):
    return [[(v>>(i*n+j))&1 for j in range(n)] for i in range(n)]

def span(basis):
    out=[0]
    for v in basis: out += [x^v for x in out]
    return out

def independent(values):
    piv={}; out=[]
    for v in values:
        w=v
        while w:
            j=w.bit_length()-1
            if j not in piv:
                piv[j]=w; out.append(v); break
            w^=piv[j]
    return out

def nullspace(rows,n):
    piv={}
    for r in rows:
        while r:
            j=r.bit_length()-1
            if j not in piv: piv[j]=r; break
            r^=piv[j]
    out=[]
    for j in range(n):
        if j in piv: continue
        v=1<<j
        for k in sorted(piv):
            if (piv[k]&v).bit_count()%2: v^=1<<k
        out.append(v)
    require(all(not ((v&r).bit_count()%2) for v in out for r in rows),'F2 residual')
    return out

def constraints(columns):
    return [sum(((col>>j)&1)<<i for i,col in enumerate(columns))
            for j in range(max(columns,default=0).bit_length())]

def tangent(q,ring=False):
    n=len(q); q=mod(q,4)
    columns=[]
    if ring:
        # Inversion over F2 uses only Q modulo four.
        aug=[sum((q[i][j]%2)<<j for j in range(n)) | (1<<(n+i)) for i in range(n)]
        for j in range(n):
            k=next(i for i in range(j,n) if (aug[i]>>j)&1)
            aug[j],aug[k]=aug[k],aug[j]
            for i in range(n):
                if i!=j and (aug[i]>>j)&1: aug[i]^=aug[j]
        diagonal=[(aug[i]>>(n+i))&1 for i in range(n)]
        shift=ring_shift()
    for k in range(n*n):
        e=unpack(1<<k,n); qe=mm(q,e)
        vals=sum(add(tr(qe),qe),[])
        if ring:
            vals+=sum(add(mm(e,shift),mm(shift,e),-1),[])
            ev=mv(qe,diagonal)
            vals += [qe[i][i]+ev[i] for i in range(n)]
            vals += [e[t][0]+e[3+t][3] for t in (1,2)]
        columns.append(sum((x%2)<<i for i,x in enumerate(vals)))
    return nullspace(constraints(columns),n*n)

def ring_shift():
    return [[int(i//3==j//3 and (i-j)%3==1) for j in range(6)] for i in range(6)]

def residue_index(v):
    return sum((x%4)<<(2*i) for i,x in enumerate(v))

def gaussian(q,sigma,bound,reduce):
    n=len(q)
    w,qr=lll_basis(q) if reduce else (ident(n),q)
    # Precompute residue permutation once; aggregation uses exact shell counts.
    mapping=[residue_index(mv(w,[(a>>(2*i))&3 for i in range(n)])) for a in range(4**n)]
    counts={}; count=0
    for v,norm in enumerate_norm(qr,bound):
        key=(residue_index(v),norm)
        counts[key]=counts.get(key,0)+1; count+=1
    amplitudes=[0.0]*(4**n)
    factors=[math.exp(-math.pi*j/sigma**2) for j in range(bound+1)]
    for (idx,norm),multiplicity in sorted(counts.items()):
        amplitudes[mapping[idx]]+=multiplicity*factors[norm]
    norm=math.sqrt(math.fsum(x*x for x in amplitudes))
    amplitudes=[x/norm for x in amplitudes]
    return amplitudes,w,qr,count

def slice_automorphisms(psi,n,g1):
    slices=[1<<j for j in range(n)]+[1^(1<<j) for j in range(1,n)]
    equations=[]; dimensions=[]
    low=[sum(((r>>j)&1)<<(2*j) for j in range(n)) for r in range(1<<n)]
    high=[2*x for x in low]
    for r in slices:
        values=[psi[low[r]+t] for t in high]
        periods=[z for z in range(1<<n) if all(abs(values[t]-values[t^z])<1e-13 for t in range(1<<n))]
        pb=independent(periods); dimensions.append(len(pb))
        require(len(periods)==1<<len(pb),'Slice period subspace')
        annihilator=nullspace(pb,n)
        for a in annihilator:
            eq=0
            for i in range(n):
                for j in range(n):
                    if (a>>i)&1 and (r>>j)&1: eq|=1<<(i*n+j)
            equations.append(sum(((eq&v).bit_count()%2)<<k for k,v in enumerate(g1)))
    coords=nullspace(equations,len(g1))
    out=[]
    for c in coords:
        v=0
        for k,g in enumerate(g1):
            if (c>>k)&1: v^=g
        out.append(v)
    return out,dimensions

def qft_experiment(psi,basis,n):
    elements=span(basis); order=len(elements); size=len(psi)
    low=[sum(((r>>j)&1)<<(2*j) for j in range(n)) for r in range(1<<n)]
    parity=[sum(((a>>(2*j))&1)<<j for j in range(n)) for a in range(size)]
    overlaps=[]; state=[]
    for element in elements:
        matrix=unpack(element,n)
        shifts=[2*low[sum((sum(matrix[i][j]*((r>>j)&1) for j in range(n))%2)<<i for i in range(n))]
                for r in range(1<<n)]
        row=array('d',(psi[a^shifts[parity[a]]]/math.sqrt(order) for a in range(size)))
        overlaps.append(math.fsum(psi[a]*psi[a^shifts[parity[a]]] for a in range(size)))
        state.append(row)
    probability=[math.fsum((-1 if (chi&u).bit_count()%2 else 1)*c for u,c in enumerate(overlaps))/order
                 for chi in range(order)]
    step=1
    while step<order:
        for start in range(0,order,2*step):
            for j in range(start,start+step):
                left,right=state[j],state[j+step]
                for a in range(size):
                    x,y=left[a],right[a]; left[a]=x+y; right[a]=x-y
        step*=2
    actual=[math.fsum(x*x for x in row)/order for row in state]
    error=max(abs(x-y) for x,y in zip(probability,actual))
    require(error<1e-12,'Blind bipartite QFT mismatch')
    support=[i for i,p in enumerate(probability) if p>1e-9]
    kernel=[u for u in range(order) if all((u&chi).bit_count()%2==0 for chi in support)]
    require(all(abs(overlaps[u]-1)<1e-12 for u in kernel),'Kernel overlap')
    nonunit=max(overlaps[u] for u in range(order) if u not in kernel)
    require(nonunit<0.9,'Non-unit overlap gap')
    return dict(group_order=order,group_dimension=len(basis),group_basis=basis,overlaps=overlaps,
                P_overlap=probability,P_bipartite=actual,bipartite_max_err=error,
                amplitude_count=order*size,H_perp=support,H=kernel,max_nonunit_overlap=nonunit),elements

def lift(q,h4,w,qr,ring):
    n=len(q); wi=inverse(w)
    target=mod(mm(mm(wi,h4),w),4)
    cols=[]
    if ring:
        shift=ring_shift()
        candidates=[]
        for j in (0,3):
            candidates.append([list(v) for v,norm in enumerate_norm(q,q[j][j],[h4[i][j] for i in range(n)]) if norm==q[j][j]])
        for a,b in itertools.product(*candidates):
            cols=[a,mv(shift,a),mv(shift,mv(shift,a)),b,mv(shift,b),mv(shift,mv(shift,b))]
            candidate=tr(cols)
            if gram(q,cols)==q and mm(candidate,candidate)==ident(n): break
        else: raise RuntimeError('No equivariant lift')
    else:
        candidates=[]
        for j in range(n):
            candidates.append([list(v) for v,norm in enumerate_norm(qr,qr[j][j],[target[i][j] for i in range(n)]) if norm==qr[j][j]])
        def search(j):
            if j==n: return tr(cols)
            for v in candidates[j]:
                if all(dot(qr,v,c)==qr[j][k] for k,c in enumerate(cols)):
                    cols.append(v); result=search(j+1)
                    if result is not None: return result
                    cols.pop()
            return None
        reduced=search(0); require(reduced is not None,'No integral lift')
        candidate=mm(mm(w,reduced),wi)
    require(mm(candidate,candidate)==ident(n),'Lift involution')
    require(gram(q,tr(candidate))==q,'Lift isometry')
    require(mod(candidate,4)==h4,'Lift residue')
    if ring: require(mm(candidate,ring_shift())==mm(ring_shift(),candidate),'Lift equivariance')
    return candidate

def split_lattice(q,h,ring):
    n=len(q); pieces=[]; projections=[]; rows_all=[]
    for sign in (-1,1):
        numer=add(ident(n),h,sign)
        require(all(x%2==0 for r in numer for x in r),'Integral projector')
        projector=[[x//2 for x in r] for r in numer]
        require(mm(projector,projector)==projector,'Idempotent projector')
        rows=lll(lattice_basis(tr(projector)),q)
        require(len(rows)==n//2,'Saturated rank')
        require(all(mv(projector,v)==v for v in rows),'Projector image')
        small=list(enumerate_norm(gram(q,rows),2 if not ring else 1))
        roots=[mv(tr(rows),v) for v,norm in small if norm==(1 if ring else 2)]
        if ring:
            v=min(roots); rows=[]
            for _ in range(3): rows.append(v); v=mv(ring_shift(),v)
        if ring:
            require(sorted(roots)==sorted(rows+[[-x for x in v] for v in rows]),'Unit X-orbits')
        block=gram(q,rows)
        pieces.append(dict(rank=len(rows),basis=rows,gram=block,determinant=det(block),
                           norm1_count=sum(norm==1 for v,norm in small),norm2_count=sum(norm==2 for v,norm in small)))
        projections.append(projector); rows_all+=rows
    cross=mm(mm(tr(projections[0]),q),projections[1])
    require(not any(sum(cross,[])),'Split orthogonality')
    require(abs(det(rows_all))==1,'Saturated combined basis')
    result=dict(projectors=projections,components=pieces,V=rows_all,split_gram=gram(q,rows_all),
                orthogonality=cross,unimodular=True)
    if ring:
        recovered=inverse(tr(rows_all))
        require(mm(tr(recovered),recovered)==q,'Recovered Gram')
        result['B_rec']=recovered
    else:
        require(all(p['determinant']==4 and p['norm2_count']==24 and p['norm1_count']==0 for p in pieces),'D4 components')
    return result

def solve_from_public_Q(Q, mode='block_split'):
    require(mode in ('r3_su2','block_split'),'Public mode')
    n=len(Q); ring=mode=='r3_su2'
    require(n==(6 if ring else 8),'Dimension')
    if ring: require(gram(Q,tr(ring_shift()))==Q and det(Q)==1,'Public ring Gram')
    psi,w,qr,count=gaussian(Q,2.0 if ring else 1.75,49 if ring else 26,not ring)
    g1=tangent(mod(Q,4),ring)
    if ring:
        require(len(g1)==5,'Scalar-trace first layer')
        basis=g1; autdim=None; slices=[]
    else:
        periods,slices=slice_automorphisms(psi,n,g1); autdim=len(periods)
        basis=independent([pack(ident(n))]+periods)
        require(len(basis)==autdim and autdim in (1,2),'Blind period dimension')
        for g in g1:
            trial=independent(basis+[g])
            if len(trial)>len(basis): basis=trial
            if len(basis)==4: break
    for element in span(basis):
        matrix=add(ident(n),[[2*x for x in r] for r in unpack(element,n)])
        require(mod(gram(Q,tr(matrix)),4)==mod(Q,4),'Subgroup mod-four isometry')
    result,elements=qft_experiment(psi,basis,n)
    central={0,pack(ident(n))}
    noncentral=[u for u in result['H'] if elements[u] not in central]
    result.update(Q=Q,mode=mode,determinant=det(Q),covolume=math.sqrt(det(Q)),
                  state_dimension=len(psi),enumerated_vectors=count,tangent_dimension=len(g1),
                  V_aut_dimension=autdim,slice_period_dimensions=slices,
                  noncentral_mod4_period_count=len(noncentral),sigma=2.0 if ring else 1.75,
                  cutoff_squared=49 if ring else 26,LLL_W=w,LLL_Qr=qr)
    small=list(enumerate_norm(qr,2))
    result.update(norm1_count=sum(norm==1 for v,norm in small),norm2_count=sum(norm==2 for v,norm in small))
    if not noncentral:
        require(not ring and autdim==1 and len(result['H'])==2 and result['norm2_count']==240,'E8 trivial kernel')
        require(det(Q)==1 and result['norm1_count']==0,'Even unimodular control')
        roots=[list(v) for v,norm in small if norm==2]
        reached={0}
        while True:
            new={j for j,v in enumerate(roots) if j not in reached and any(dot(qr,v,roots[k]) for k in reached)}
            if not new: break
            reached.update(new)
        require(len(reached)==240,'Connected E8 root graph')
        result['root_graph_connected']=True
        result['status']='ZERO_GAIN_INDECOMPOSABLE'
        return result
    u=noncentral[0]
    h4=mod(add(ident(n),[[2*x for x in r] for r in unpack(elements[u],n)]),4)
    lifted=lift(Q,h4,w,qr,ring)
    result.update(h4=h4,h_mod=lifted,split=split_lattice(Q,lifted,ring),split_group_index=u)
    annihilation=max(abs(p) for chi,p in enumerate(result['P_overlap']) if (chi&u).bit_count()%2)
    require(annihilation<1e-12,'Split character annihilation')
    result['annihilation_max']=annihilation
    require(len(result['H'])==4,'Nontrivial kernel order')
    if ring: require(len(result['H_perp'])==8,'Ring Fourier support')
    if ring:
        # Via the unimodular orthonormal recovery, shell counts are bounded by
        # (2 sqrt(k)+1)^6 <= 729 k^3. The omitted amplitude l1 bound squared
        # bounds the omitted mod-four vector squared norm, before normalization.
        ratio=math.exp(-3.14/4)*(51/50)**3
        tail_l1=729*50**3*math.exp(-3.14*50/4)/(1-ratio)
        require(tail_l1**2<1e-16,'Gaussian squared-tail bound')
        result['tail_squared_norm_bound']=tail_l1**2
        result['tail_scope']='Squared norm of omitted mod-four amplitude vector; not an amplitude-error bound.'
    else:
        require(det(Q)==16 and result['norm1_count']==0 and result['norm2_count']==48,'D4 root census')
    result['status']='BLIND_RECOVERY' if ring else 'BLIND_ORTHOGONAL_SPLIT'
    return result

def generate_secret_instances():
    B=ident(6)
    for i in range(3):
        for j in range(3): B[i+3][j]=[2,1,0][(i-j)%3]
    B_inv=inverse(B)
    h_true=mm(mm(B_inv,[[(-1 if i<3 else 1)*int(i==j) for j in range(6)] for i in range(6)]),B)
    Gd4=[[2,-1,0,0],[-1,2,-1,-1],[0,-1,2,0],[0,-1,0,2]]
    Gd4d4=[[Gd4[i%4][j%4] if i//4==j//4 else 0 for j in range(8)] for i in range(8)]
    coords=[[F(1,2)]*8]+[[F(int(j==i)-int(j==7)) for j in range(8)] for i in range(1,7)]+[[F(2*int(j==7)) for j in range(8)]]
    Ge8=[[int(x) for x in r] for r in mm(coords,tr(coords))]
    U=ident(8)
    for i,j,s in [(0,4,1),(5,1,-1),(2,6,1),(7,3,1),(4,2,1),(1,7,1),(6,0,-1),(3,5,1)]:
        for k in range(8): U[k][j]+=s*U[k][i]
    require(abs(det(U))==1,'Scrambler determinant')
    require(det(B)==1 and det(Gd4d4)==16 and det(Ge8)==1,'Fixture determinants')
    return [(mm(tr(B),B),'r3_su2',B_inv,h_true),
            (mm(mm(tr(U),Gd4d4),U),'block_split',None,None),
            (mm(mm(tr(U),Ge8),U),'block_split',None,None)]

def audit_blindness(raw_source):
    tree=ast.parse(raw_source)
    functions={node.name:node for node in tree.body if isinstance(node,ast.FunctionDef)}
    banned={'B','B_inv','B_inverse','U','U_inv','secret','lift_table','h_true','h_secret','Gd4','Gd4d4','Ge8','generate_secret_instances'}
    dangerous={'globals','locals','eval','exec','compile','getattr','__import__','open','vars'}
    approved={'math','F','array','itertools','RuntimeError'}
    builtins={'len','range','sum','zip','list','map','int','float','bool','tuple','set','dict','sorted','min','max','abs','all','any','enumerate','next'}
    pending=['solve_from_public_Q']; visited=set()
    require([a.arg for a in functions[pending[0]].args.args]==['Q','mode'],'Blind entry signature')
    while pending:
        name=pending.pop()
        if name in visited: continue
        visited.add(name); node=functions[name]
        locals_set={x.id for x in ast.walk(node) if isinstance(x,ast.Name) and isinstance(x.ctx,ast.Store)}
        locals_set.update(x.arg for x in ast.walk(node) if isinstance(x,ast.arg))
        locals_set.update(x.name for x in ast.walk(node) if isinstance(x,ast.FunctionDef))
        for x in ast.walk(node):
            require(not isinstance(x,(ast.Global,ast.Nonlocal,ast.Import,ast.ImportFrom)),'Blind dynamic scope')
            if isinstance(x,ast.arg): require(x.arg not in banned,'Secret parameter')
            if isinstance(x,ast.Name):
                require(x.id not in banned|dangerous,'Secret or dynamic reference')
                if x.id in functions:
                    pending.append(x.id)
                elif isinstance(x.ctx,ast.Load):
                    require(x.id in locals_set|approved|builtins,'Unapproved blind global: '+x.id)
            if isinstance(x,ast.Attribute):
                require(x.attr not in banned and not x.attr.startswith('__'),'Blind attribute')
    return dict(entry='solve_from_public_Q',inputs=['Q','mode'],functions=sorted(visited),secret_references=0)

def main():
    raw_source = Path(__file__).resolve().read_bytes()
    blind_check = audit_blindness(raw_source)
    require(blind_check["secret_references"] == 0, "Blindness check failed")

    fixtures = generate_secret_instances()
    labels = ["Module-LIP (p=3, toy)", "D4 (+) D4 (det Q=16)", "E8 (det Q=1)"]
    for label, (Q, mode, B_inv, h_true) in zip(labels, fixtures):
        res = solve_from_public_Q(Q, mode)
        if mode == "r3_su2":
            assoc = mm(res["split"]["B_rec"], B_inv)
            require(res["h_mod"] in (h_true, [[-x for x in r] for r in h_true]), "p=3 involution mismatch")
            # Check signed cyclic shift associates up to block swap
            b00 = [r[:3] for r in assoc[:3]]
            b01 = [r[3:] for r in assoc[:3]]
            b10 = [r[:3] for r in assoc[3:]]
            b11 = [r[3:] for r in assoc[3:]]
            is_shift = lambda blk: sum(abs(blk[i][0]) for i in range(3)) == 1 and all(
                blk[i][j] == blk[(i - j) % 3][0] for i in range(3) for j in range(3)
            )
            is_zero = lambda blk: all(x == 0 for r in blk for x in r)
            require(
                (is_shift(b00) and is_shift(b11) and is_zero(b01) and is_zero(b10))
                or (is_shift(b01) and is_shift(b10) and is_zero(b00) and is_zero(b11)),
                "p=3 associate/swap check failed",
            )
        print(
            f"  [PASS] {label:<24} | m={len(Q)} | joint_amps={res['amplitude_count']:>9,} "
            f"| max_qft_err={res['bipartite_max_err']:.2e} | status={res['status']}"
        )


if __name__ == "__main__":
    main()
