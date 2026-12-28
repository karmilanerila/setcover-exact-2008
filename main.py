"""Exact minimum set cover: rarest-element relabel, domination pruning,
packed-gain greedy UB, packing LB, iterative-deepening DFS branching on
rarest uncovered element with gain buckets, dominance skip, failed memo."""
DOM=True  # dominance skip in DFS branch enumeration
def solve_one(U, masks):
    full=(1<<U)-1; union=0
    for m in masks: union|=m
    if union!=full: return -1
    deg=[0]*U
    for m in masks:
        mm=m
        while mm:
            lsb=mm&-mm; deg[lsb.bit_length()-1]+=1; mm^=lsb
    perm=sorted(range(U),key=lambda e:deg[e])
    inv=[0]*U
    for new,old in enumerate(perm): inv[old]=new
    rmasks=[]
    for m in masks:
        nm=0; mm=m
        while mm:
            lsb=mm&-mm; nm|=1<<inv[lsb.bit_length()-1]; mm^=lsb
        rmasks.append(nm)
    ms=sorted(set(rmasks),key=lambda x:-x.bit_count()); keep=[]
    maxsz=ms[0].bit_count()
    for m in ms:
        if m.bit_count()<maxsz:
            for k in keep:
                if m|k==k: break
            else: keep.append(m)
        else: keep.append(m)
    masks=keep
    elem_sets=[[] for _ in range(U)]; compat=[0]*U
    for m in masks:
        mm=m
        while mm:
            lsb=mm&-mm; e=lsb.bit_length()-1
            elem_sets[e].append(m); compat[e]|=m; mm^=lsb
    compat_by_lsb={1<<e:compat[e] for e in range(U)}
    elem_by_lsb={1<<e:tuple(elem_sets[e]) for e in range(U)}
    sizes=sorted((m.bit_count() for m in masks),reverse=True)
    prefix=[0]
    for s in sizes: prefix.append(prefix[-1]+s)
    unc=full; ub=0
    while unc:
        best=-1; bm=0
        for m in masks:
            g=(m&unc).bit_count()
            if g>best: best=g; bm=m
        unc&=~bm; ub+=1
    avail=full; pack=0
    while avail:
        lsb=avail&-avail; pack+=1; avail&=~compat_by_lsb[lsb]
    lb=pack
    while prefix[lb]<U: lb+=1
    if lb>=ub: return ub
    failed={}
    buckets_by_depth=[[[] for _ in range(maxsz+1)] for _ in range(64)]
    def dfs(unc, depth):
        if not unc: return True
        if depth==0: return False
        if unc.bit_count()>prefix[depth]: return False
        prev=failed.get(unc,-1)
        if prev>=depth: return False
        avail=unc; pack=0
        while avail:
            lsb=avail&-avail; pack+=1
            if pack>depth:
                failed[unc]=depth; return False
            avail&=~compat_by_lsb[lsb]
        pc=unc.bit_count()
        if depth==1:
            for m in elem_by_lsb[unc&-unc]:
                if m&unc==unc: return True
            failed[unc]=depth; return False
        min_gain=pc-prefix[depth-1]
        buckets=buckets_by_depth[depth]
        for m in elem_by_lsb[unc&-unc]:
            g=(m&unc).bit_count()
            if g>=min_gain: buckets[g].append(m)
        seen=[]; found=False
        for gain in range(maxsz,max(min_gain,1)-1,-1):
            for m in buckets[gain]:
                if DOM:
                    g=m&unc; dominated=False
                    for s in seen:
                        if g|s==s: dominated=True; break
                    if dominated: continue
                    seen.append(g)
                if dfs(unc&~m, depth-1):
                    found=True; break
            if found: break
        for b in buckets: b.clear()
        if found: return True
        if depth>prev: failed[unc]=depth
        return False
    for d in range(lb, ub):
        if dfs(full, d): return d
    return ub
def solve_data(data):
    nums=list(map(int,data.split())); i=1; T=nums[0]; out=[]
    for _ in range(T):
        U=nums[i]; M=nums[i+1]; i+=2; masks=[]
        for _ in range(M):
            k=nums[i]; i+=1; m=0
            for j in range(i,i+k): m|=1<<nums[j]
            i+=k; masks.append(m)
        out.append(solve_one(U,masks))
    return out
def main():
    import os, sys
    if os.path.isdir('/input'):
        names=[n for n in os.listdir('/input') if n.endswith('.in')]
        if names:
            os.makedirs('/output',exist_ok=True)
            for n in names:
                with open('/input/'+n) as fh: data=fh.read()
                out=solve_data(data)
                with open('/output/'+n[:-3]+'.out','w') as fh:
                    fh.write('\n'.join(map(str,out))+'\n')
            return
    data=sys.stdin.read()
    if data.strip():
        sys.stdout.write('\n'.join(map(str,solve_data(data)))+'\n')
if __name__=='__main__':
    main()
