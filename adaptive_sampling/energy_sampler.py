#!/usr/bin/env python3
"""
Author: Jinyu Lin
Affiliation: ShanghaiTech University
Contact: linjy2022@shanghaitech.edu.cn
"""
"""Frozen two-energy-band tree/DP sampler; standalone production port.
Copied numerical operations from verified manuscript v4 threshold sampler.
Default T=20, epsilon=.10; no dependency on manuscript data or benchmarks.
Density reconstruction MUST use returned frame weights with the Full bandwidth.
"""
import heapq
import numpy as np
from numba import njit
from scipy.ndimage import gaussian_filter, gaussian_filter1d
EPS=np.array([.05,.10,.15])


def draw(groups, labels, populations, allocation, n_full, seed):
    rng = np.random.default_rng(seed)
    selected = np.sort(np.concatenate([rng.choice(indices, size=int(m), replace=False)
                                      for indices, m in zip(groups, allocation)]))
    weights = populations[labels[selected]] / (n_full * allocation[labels[selected]])
    assert len(np.unique(selected)) == int(allocation.sum())
    assert abs(weights.sum() - 1) < 1e-12
    return selected, weights

def grid_geometry(z, n_full):
    span = np.ptp(z, axis=0)
    scott = float(n_full ** (-1 / 6))
    # Solve h_eff >= .6 * (span+12*h_eff)/96 once, for every method/spec.
    h = np.maximum(scott, .6 * span / (96 - 12 * .6))
    bounds = np.vstack([z.min(axis=0) - 6 * h, z.max(axis=0) + 6 * h])
    return bounds, h, scott

def grid_indices(z, bounds, grid):
    delta = (bounds[1] - bounds[0]) / grid
    ij = np.floor((z - bounds[0]) / delta).astype(int)
    assert (ij >= 0).all() and (ij < grid).all()
    return ij[:, 1] * grid + ij[:, 0], delta

class KernelStats:
    def __init__(self, z, energy):
        self.n = len(z)
        self.bounds, self.bandwidth, _ = grid_geometry(z, self.n)
        self.bins, self.delta = grid_indices(z, self.bounds, 96)
        self.sigma = self.bandwidth[::-1]/self.delta[::-1]
        x = gaussian_filter1d(np.eye(96), self.sigma[1], axis=0, mode='constant', truncate=6)
        y = gaussian_filter1d(np.eye(96), self.sigma[0], axis=0, mode='constant', truncate=6)
        self.diag = np.outer((y*y).sum(axis=0), (x*x).sum(axis=0)).ravel()
        self.counts = np.bincount(self.bins, minlength=96*96)
        self.full = self.field(self.counts/self.n)
        self.denominator = float(np.sum(self.full**2))
        self.full_trace = self.trace(self.counts, self.n)
        self.full_grad = np.gradient(self.full, self.delta[1], self.delta[0])
        occupied = self.counts.reshape(96,96)>0
        esum = np.bincount(self.bins, weights=energy, minlength=96*96).reshape(96,96)
        mean_energy = np.divide(esum, self.counts.reshape(96,96), out=np.zeros((96,96)), where=occupied)
        self.masks = {'all':np.ones((96,96),bool),
                      'low_density':occupied&(self.full<=np.quantile(self.full[occupied],.25)),
                      'high_energy':occupied&(mean_energy>=.8)}

    def field(self, hist):
        return gaussian_filter(hist.reshape(96,96), self.sigma, mode='constant', truncate=6)

    def trace(self, counts, n):
        if n <= 1 or np.count_nonzero(counts) <= 1:
            return 0.
        mean = self.field(counts/n)
        return max(0., float((counts@self.diag - n*np.sum(mean**2))/(n-1)))

    def leaf(self, ids, identity, z):
        counts = np.bincount(self.bins[ids], minlength=96*96)
        return {'ids':ids, 'id':identity, 'n':len(ids), 'trace':self.trace(counts,len(ids)),
                'spatial_variance':np.var(z[ids],axis=0) if len(ids)>1 else np.zeros(2)}

def exact_variance(pop, traces, allocation, n):
    return float(np.sum((pop/n)**2*(1-allocation/pop)*traces/allocation))

class FastStats(KernelStats):
    def trace(self,counts,n):
        occupied=np.flatnonzero(counts)
        if n<=1 or len(occupied)<=1:return 0.
        yy,xx=np.divmod(occupied,96);r=np.asarray(6*self.sigma+.5,dtype=int)
        y0=max(0,int(yy.min())-r[0]);y1=min(96,int(yy.max())+r[0]+1)
        x0=max(0,int(xx.min())-r[1]);x1=min(96,int(xx.max())+r[1]+1)
        mean=gaussian_filter(counts.reshape(96,96)[y0:y1,x0:x1]/n,self.sigma,mode='constant',truncate=6)
        return max(0.,float((counts@self.diag-n*np.sum(mean**2))/(n-1)))

@njit(cache=True)
def allocations(pop,traces,n,denominator,proportional=False):
    """Same optimal integer allocation as benchmark 38, compiled for dense H."""
    h=len(pop);m=np.ones(h,np.int64);c=(pop/n)**2*traces/denominator
    v=np.sum(c*(1-m/pop)/m);total=h
    out=np.zeros((3,h),np.int64);ks=np.zeros(3,np.int64);noise=np.zeros(3);previous=np.full(3,np.nan)
    queue=[(0.,np.int64(-1))];heapq.heappop(queue)
    for i in range(h):
        if pop[i]>1:
            p=2/pop[i] if proportional else -c[i]/2
            heapq.heappush(queue,(p,np.int64(i)))
    remaining=3;last=np.nan
    while remaining:
        for j in range(3):
            if ks[j]==0 and v<=EPS[j]**2+1e-15:
                out[j]=m;ks[j]=total;noise[j]=np.sqrt(max(0.,np.sum(c*(1-m/pop)/m)));previous[j]=last;remaining-=1
        if not remaining:break
        _,i=heapq.heappop(queue);last=np.sqrt(max(0.,v));v-=c[i]/(m[i]*(m[i]+1));m[i]+=1;total+=1
        if total%128==0 or v<=0:v=np.sum(c*(1-m/pop)/m)
        if m[i]<pop[i]:
            p=(m[i]+1)/pop[i] if proportional else -c[i]/(m[i]*(m[i]+1))
            heapq.heappush(queue,(p,np.int64(i)))
    return out,ks,noise,previous

@njit(cache=True)
def minplus(a,c,cap):
    size=min(cap,len(a)+len(c)-2)+1
    result=np.full(size,np.inf);arg=np.full(size,-1,np.int32)
    for i in range(1,min(len(a),size)):
        if not np.isfinite(a[i]):continue
        for j in range(1,min(len(c),size-i)):
            value=a[i]+c[j]
            if value<result[i+j]-1e-16:
                result[i+j]=value;arg[i+j]=i
    return result,arg

def energy_labels(energy,mode,seed=0):
    if mode=='none':return np.zeros(len(energy),dtype=int)
    if mode=='shuffle':energy=np.random.default_rng(seed).permutation(energy);mode='width5'
    if mode.startswith('width'):
        k=int(mode[5:]);return np.minimum((np.clip(energy,0,1)*k).astype(int),k-1)
    if mode=='quantile5':
        edges=np.unique(np.quantile(energy,[.2,.4,.6,.8]))
        return np.searchsorted(edges,energy,side='right')
    raise ValueError(mode)

def cut_at(ids,z,axis,q):
    values=z[ids,axis];pos=min(len(ids)-1,int(len(ids)*q))
    threshold=np.partition(values,pos)[pos];left=values<threshold
    if not left.any():left=values<=threshold
    if not left.any() or left.all():return None
    return ids[left],ids[~left]

class Tree:
    def __init__(self,z,energy,stats,mode='width5',qs=(.5,),seed=0,objective='neyman'):
        self.z=z;self.stats=stats;self.qs=qs;self.objective=objective;self.nodes={};self.leaves={};self.queue=[];self.serial=0
        labels=energy_labels(energy,mode,seed)
        self.roots=[];self.events=[]
        for band in np.unique(labels):self.roots.append(self.add(np.flatnonzero(labels==band)))
        self.initial=list(self.roots)

    def add(self,ids,ready=None):
        identity=self.serial;self.serial+=1
        leaf=self.stats.leaf(ids,identity,self.z) if ready is None else ready.copy()
        leaf['id']=identity;leaf['children']=None
        self.nodes[identity]=leaf;self.leaves[identity]=leaf
        if leaf['trace']>1e-20:
            if self.objective=='spatial':
                axis=int(np.argmax(leaf['spatial_variance']));parts=cut_at(ids,self.z,axis,.5)
                if parts is not None:
                    children=[self.stats.leaf(p,-1,self.z) for p in parts]
                    heapq.heappush(self.queue,(-leaf['n']*leaf['spatial_variance'].sum(),identity,axis,.5,children))
                return identity
            best=None
            for axis in range(self.z.shape[1]):
                for q in self.qs:
                    parts=cut_at(ids,self.z,axis,q)
                    if parts is None:continue
                    children=[self.stats.leaf(p,-1,self.z) for p in parts]
                    gain=leaf['n']*np.sqrt(leaf['trace'])-sum(c['n']*np.sqrt(c['trace']) for c in children)
                    if self.objective=='one_per_layer':
                        gain=leaf['n']*(leaf['n']-1)*leaf['trace']-sum(c['n']*(c['n']-1)*c['trace'] for c in children)
                    if best is None or gain>best[0]+1e-14:best=(gain,axis,q,children)
            if best and best[0]>1e-14:heapq.heappush(self.queue,(-best[0],identity,best[1],best[2],best[3]))
        return identity

    def grow(self,cap):
        while self.queue and len(self.leaves)<cap:
            _,identity,axis,q,children=heapq.heappop(self.queue)
            del self.leaves[identity]
            self.nodes[identity]['split_axis']=axis
            new=[self.add(c['ids'],c) for c in children]
            self.nodes[identity]['children']=new;self.events.append((identity,new))
        return self

    def stages(self,cap):
        leaves=set(self.initial);yield [self.nodes[i] for i in sorted(leaves)]
        for identity,new in self.events:
            if len(leaves)>=cap:break
            leaves.remove(identity);leaves.update(new)
            yield [self.nodes[i] for i in sorted(leaves)]

def dense_designs(tree,cap,dense=True,proportional=False):
    best={};profile=[]
    final_h=min(cap,len(tree.leaves))
    for si,leaves in enumerate(tree.stages(cap)):
        h=len(leaves)
        if not dense and si!=0 and h!=final_h and h not in [8,16,32,64,128,256,512,1024]:continue
        if best and all(h>conf['k'] for conf in best.values()):break
        pop=np.array([l['n'] for l in leaves],np.int64);traces=np.array([l['trace'] for l in leaves])
        out,ks,noise,previous=allocations(pop,traces,tree.stats.n,tree.stats.denominator,proportional)
        for j,eps in enumerate(EPS):
            config={'k':int(ks[j]),'noise':float(noise[j]),'previous_noise':None if np.isnan(previous[j]) else float(previous[j]),
                    'allocation':out[j].copy(),'leaves':leaves}
            profile.append({'epsilon':float(eps),'strata':h,'k':config['k'],'noise':config['noise']})
            if eps not in best or (config['k'],h)<(best[eps]['k'],len(best[eps]['leaves'])):best[eps]=config
    return best,profile

def tree_dp(tree,cap,budget_cap):
    """Exact minimum variance over all prunings and integer quotas of this tree.

    DP_node(K)=min(single-parent sampling variance, min_i DP_left(i)+DP_right(K-i)).
    Forest roots are mandatory energy strata and combined by min-plus convolution.
    """
    active={i:None for i in tree.initial}
    active_leaves=len(tree.initial)
    for identity,new in tree.events:
        if active_leaves>=cap:break
        active[identity]=new
        for i in new:active[i]=None
        active_leaves+=1
    dp={};args={}
    for identity in sorted(active,reverse=True):
        leaf=tree.nodes[identity];n=leaf['n'];maximum=min(n,budget_cap)
        k=np.arange(maximum+1);v=np.full(maximum+1,np.inf)
        c=(n/tree.stats.n)**2*leaf['trace']/tree.stats.denominator
        v[1:]=c*(1/k[1:]-1/n)
        arg=np.full(maximum+1,-1,np.int32)
        children=active[identity]
        if children:
            merged,which=minplus(dp[children[0]],dp[children[1]],budget_cap)
            take=merged<v[:len(merged)]-1e-16
            v[:len(merged)][take]=merged[take];arg[:len(merged)][take]=which[take]
        dp[identity]=v;args[identity]=arg
    forest=dp[tree.roots[0]];forest_args=[]
    for root in tree.roots[1:]:
        forest,arg=minplus(forest,dp[root],budget_cap);forest_args.append(arg)
    best={}
    def recover(identity,k,out):
        decision=args[identity][k]
        if decision<0:out.append((tree.nodes[identity],k))
        else:
            children=active[identity];recover(children[0],int(decision),out);recover(children[1],int(k-decision),out)
    for eps in EPS:
        feasible=np.flatnonzero(forest<=eps**2+1e-15)
        assert len(feasible),('Budget cap insufficient',cap,budget_cap,eps)
        k=int(feasible[0]);quotas=[0]*len(tree.roots);rest=k
        for j in range(len(tree.roots)-1,0,-1):
            left=int(forest_args[j-1][rest]);quotas[j]=rest-left;rest=left
        quotas[0]=rest;out=[]
        for root,quota in zip(tree.roots,quotas):recover(root,quota,out)
        out.sort(key=lambda x:x[0]['id'])
        leaves=[item[0] for item in out];allocation=np.array([item[1] for item in out],np.int64)
        pop=np.array([l['n'] for l in leaves]);traces=np.array([l['trace'] for l in leaves])
        actual=exact_variance(pop,traces,allocation,tree.stats.n)/tree.stats.denominator
        assert np.isclose(actual,forest[k],rtol=1e-10,atol=1e-14)
        best[eps]={'k':k,'noise':float(np.sqrt(max(0.,actual))),
                   'previous_noise':None if k==0 or not np.isfinite(forest[k-1]) else float(np.sqrt(max(0.,forest[k-1]))),
                   'allocation':allocation,'leaves':leaves}
    return best

def warmup():
    allocations(np.array([3,5],np.int64),np.array([.2,.3]),8,1.)
    minplus(np.array([np.inf,.2,.1]),np.array([np.inf,.3,.1]),4)

def fit(z,energy,stats):
    tree=Tree(z,energy,stats,'width2',(.25,.5,.75)).grow(len(z))
    dense,_=dense_designs(tree,len(z))
    return tree_dp(tree,len(z),dense[.05]['k'])

def expand(pop,traces,m,n,last):
    """Exact greedy extra quotas, holding the original selected strata fixed."""
    m=m.copy();first=int(m.sum());last=max(first,min(n,int(last)));path=[m.copy()]
    coefficients=(pop/n)**2*traces
    queue=[(-coefficients[h]/(m[h]*(m[h]+1)),h) for h in range(len(m)) if m[h]<pop[h]]
    heapq.heapify(queue)
    for _ in range(first,last):
        _,h=heapq.heappop(queue);m[h]+=1;path.append(m.copy())
        if m[h]<pop[h]:heapq.heappush(queue,(-coefficients[h]/(m[h]*(m[h]+1)),h))
    return np.asarray(path)

def choose_batch_threshold(n_full,k_noise):
    """Minimize batch retained count with strict actual ordering, T=20..100.

    k_noise must already meet the chosen density precision. This helper checks
    the count/boundary constraints; it does not certify Random performance.
    """
    n=np.asarray(n_full);base=np.asarray(k_noise)
    if n.ndim!=1 or not len(n) or base.shape!=n.shape or not np.isfinite(n).all() or not np.isfinite(base).all():raise ValueError('Nonempty aligned finite vectors required.')
    if (n<1).any() or (base<1).any() or (base>n).any() or not np.equal(n,np.floor(n)).all() or not np.equal(base,np.floor(base)).all():raise ValueError('Integer counts require 1<=K_noise<=N.')
    n=n.astype(np.int64);base=base.astype(np.int64);rank=[]
    for th in range(20,101):
        k=np.where(n<=th,n,np.minimum(n,np.maximum(base,th+1)));full=n[k==n];compressed=k[k<n]
        if not len(compressed):continue
        if len(full) and full.max()>=compressed.min():continue
        rank.append({'threshold':th,'total_k':int(k.sum()),'max_uncompressed_n':int(full.max()) if len(full) else None,
                     'min_compressed_k':int(compressed.min()),'compressed_cases':int(len(compressed))})
    if not rank:raise ValueError('No threshold in 20..100 permits compression and strict actual batch ordering.')
    return min(rank,key=lambda r:(r['total_k'],r['threshold']))

def sample(xy,energy,epsilon=.10,threshold=20,seed=20261013):
    xy=np.asarray(xy,float);energy=np.asarray(energy,float)
    if xy.ndim!=2 or xy.shape[1]!=2 or len(xy)==0 or energy.shape!=(len(xy),):raise ValueError('Expected nonempty Nx2 coordinates and N scores.')
    if not np.isfinite(xy).all() or not np.isfinite(energy).all() or (energy<0).any() or (energy>1).any():raise ValueError('Finite coordinates and energy in [0,1] required.')
    ep=next((x for x in EPS if abs(epsilon-x)<1e-12),None)
    if ep is None:raise ValueError('Validated precision targets: .05, .10, .15.')
    if not isinstance(threshold,(int,np.integer)) or not 20<=threshold<=100:raise ValueError('Threshold must be an integer from 20 to 100.')
    n=len(xy);meta={'n_full':n,'epsilon':float(ep),'threshold':int(threshold),'seed':int(seed),
                    'policy':'Full when N<=T; otherwise min(N,max(K_noise,T+1)); fixed-stratum optimal extra quotas.',
                    'ordering_scope':'Strict ordering of actual compressed/uncompressed cases was tested at epsilon=.10 on the benchmark scope; no universal guarantee for new cases.'}
    if n<=threshold:
        return {'frame_ids':np.arange(1,n+1),'weights':np.full(n,1/n),
                'metadata':{**meta,'k':n,'k_noise':None,'exact_density_noise':0.,'compressed':False,'entered_sampling':False}}
    sd=xy.std(axis=0,ddof=1);sd=np.where(sd>1e-12,sd,1.);z=(xy-xy.mean(axis=0))/sd
    stats=FastStats(z,energy);best=fit(z,energy,stats)[ep]
    pop=np.array([l['n'] for l in best['leaves']]);traces=np.array([l['trace'] for l in best['leaves']])
    k=min(n,max(best['k'],threshold+1));m=expand(pop,traces,best['allocation'],n,k)[-1]
    groups=[l['ids'] for l in best['leaves']];labels=np.empty(n,np.int32)
    for h,ids in enumerate(groups):labels[ids]=h
    ids,w=draw(groups,labels,pop,m,n,int(seed))
    noise=float(np.sqrt(exact_variance(pop,traces,m,n)/stats.denominator));assert noise<=ep+1e-11
    return {'frame_ids':ids+1,'weights':w,'labels':labels,'population':pop,'allocation':m,'trace':traces,
            'denominator':stats.denominator,'full_trace':stats.full_trace,'metadata':{**meta,'k':k,'k_noise':best['k'],'strata':len(pop),
            'exact_density_noise':noise,'compressed':k<n,'entered_sampling':True}}
