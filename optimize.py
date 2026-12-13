import os
for key in ('VECLIB_MAXIMUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'
import argparse
import json
import time
from pathlib import Path
import numpy as np
from numpy.polynomial import chebyshev as cheb
from scipy.special import roots_legendre
from scipy.linalg import solve_triangular
from scipy.sparse import csc_matrix
from scipy.sparse.linalg import splu
from scipy.optimize import minimize


class Grid:
    """Finite volumes with periodic or reflecting sides and optional half-height reduction."""

    def __init__(self, width, depth, stretch, periodic, folded, cluster):
        self.width=width
        self.periodic=periodic
        self.folded=folded
        if folded:
            assert width%2==0 and not periodic
        param=np.arange(depth+1)/(depth+.5*folded)
        half=np.sinh(stretch*param)/(2*np.sinh(stretch))
        if cluster:
            sample=np.linspace(0,1,5001)
            height=.5*np.sinh(stretch*sample)/np.sinh(stretch)
            cumulative=sample+cluster*np.arctan(height/.026) if cluster>0 else sample-cluster*np.arccos(1-2*height)
            half=np.interp(param*cumulative[-1],cumulative,height)
        nodes=np.r_[half,1-half[-1-int(not folded)::-1]]
        self.dy=np.diff(nodes)[:,None]
        self.height=(self.dy[:-1]+self.dy[1:])/2
        self.mid=(nodes[1:]+nodes[:-1])/2
        ids=np.arange((len(nodes)-2)*width).reshape(-1,width)
        self.ids=ids
        left=ids if periodic else ids[:,:-1]
        right=np.roll(ids,-1,axis=1) if periodic else ids[:,1:]
        self.left,self.right=left,right
        self.depth=depth if folded else len(ids)
        ids=ids[:self.depth]
        src=np.r_[left[:self.depth].ravel(),ids[:-1].ravel()]
        dst=np.r_[right[:self.depth].ravel(),ids[1:].ravel()]
        rows=np.r_[ids.ravel(),src,dst]
        cols=np.r_[ids.ravel(),dst,src]
        if folded:
            rows=np.r_[rows,ids[-1]]
            cols=np.r_[cols,ids[-1,::-1]]
        pattern=csc_matrix((np.ones(rows.size),(rows,cols)))
        pattern.data=np.arange(pattern.nnz)
        self.order=np.asarray(pattern[rows,cols]).ravel()
        self.pattern=pattern

    def solve(self, corners, length):
        """Return heat flux and derivatives with respect to corner values and log period."""
        span=length if self.periodic else length/2
        dx=span/self.width
        if self.periodic:
            horizontal=np.diff(corners,axis=0)/2
            vertical=(np.roll(corners,1,axis=1)-corners)/2
        else:
            horizontal=np.diff(corners[:,1:-1],axis=0)/2
            vertical=-np.diff(corners,axis=1)/2
        diffx=self.height/dx
        diffy=dx/self.dy
        diag=np.broadcast_to(diffy[1:]+diffy[:-1]+2*diffx,self.ids.shape).copy()
        if not self.periodic:
            diag[:,[0,-1]]-=diffx
        stop=self.depth
        vals=np.r_[diag[:stop].ravel(),(horizontal-diffx)[:stop].ravel(),(vertical[1:stop]-diffy[1:stop]).ravel(),
                   (-horizontal-diffx)[:stop].ravel(),(-vertical[1:stop]-diffy[1:stop]).ravel()]
        if self.folded:
            vals=np.r_[vals,diffy[stop]-vertical[stop]]
        self.pattern.data=np.bincount(self.order,weights=vals)
        factor=splu(self.pattern,permc_spec='MMD_AT_PLUS_A',diag_pivot_thresh=0,options={'SymmetricMode':True})
        rhs=np.zeros(stop*self.width)
        rhs[:self.width]=diffy[0,0]*(.5 if self.folded else 1.)
        temp=factor.solve(rhs)
        dual=factor.solve(rhs,trans='T')
        if self.folded:
            temp=np.r_[.5+temp,.5-temp[::-1]]
            dual=np.r_[.5+dual,.5-dual[::-1]]
        nu=temp[-self.width:].mean()/self.dy[-1,0]
        left,right=self.left,self.right
        horizontal=(dual[left]*temp[right]-dual[right]*temp[left])/(2*span)
        xterm=np.sum(diffx*(dual[left]-dual[right])*(temp[left]-temp[right]))/span
        temp=temp.reshape(self.ids.shape)
        dual=dual.reshape(self.ids.shape)
        vertical=(dual[:-1]*temp[1:]-dual[1:]*temp[:-1])/(2*span)
        grad=np.zeros_like(corners)
        faces=grad if self.periodic else grad[:,1:-1]
        faces[1:]+=horizontal
        faces[:-1]-=horizontal
        if self.periodic:
            grad[1:-1]+=np.roll(vertical,-1,axis=1)-vertical
        else:
            grad[1:-1,1:]-=vertical
            grad[1:-1,:-1]+=vertical
        return nu,grad, -2*xterm-np.sum(corners*grad)


class Search:
    """Power-normalized Fourier–Chebyshev search in fixed Cholesky coordinates."""

    def __init__(self,args,length):
        self.args=args
        self.base=length
        self.grid=Grid(args.width,args.depth,args.stretch,args.full,args.sym and not args.full,args.cluster)
        modes=np.arange(1,args.modes+1)
        phase=np.pi*np.arange(args.width+1)/args.width
        self.trig=np.sin(np.outer(modes,phase))
        self.trig[:,[0,-1]]=0
        if args.full:
            phase=2*phase[1:]
            self.trig=np.vstack((np.sin(np.outer(modes,phase)),np.cos(np.outer(np.arange(args.modes+1),phase))))
            modes=np.r_[modes,0,modes]
        self.modes=modes
        count=args.degree
        index=np.arange(count)
        basis=np.eye(count+4,count)
        basis[index+2,index]=-2*(index+2)/(index+3)
        basis[index+4,index]=(index+1)/(index+3)
        nodes,weights=roots_legendre(count+6)
        self.nodes=nodes
        self.values=cheb.chebvander(nodes,count+3)@basis
        self.wall=cheb.chebvander(2*self.grid.mid-1,count+3)@basis
        self.wall[[0,-1]]=0
        self.grams=[]
        for order in range(3):
            coeff=cheb.chebder(basis,m=order,scl=2)
            vals=cheb.chebvander(nodes,len(coeff)-1)@coeff
            self.grams.append((vals.T*(weights/2))@vals)
        self.root=np.linalg.cholesky(self.metric(length)).transpose(0,2,1)
        self.inv=np.array([solve_triangular(root,np.eye(count)) for root in self.root])
        self.mask=np.ones((len(modes),count),bool)
        if args.sym:
            self.mask=(modes[:,None]+index)%2==1
            if args.full:
                self.mask[args.modes:]=~self.mask[args.modes:]
        self.calls=0
        self.start=time.time()

    def metric(self,length):
        wave=(2*np.pi*self.modes[:,None,None]/length)**2
        mass,slope,bend=self.grams
        weight=np.where(wave==0,1,.5)
        return weight*(bend+2*wave*slope+wave**2*mass)

    def initial(self,source):
        args=self.args
        coeff=np.zeros(self.mask.shape)
        if source:
            for kind,offset in [('sin',-1),('cos',args.modes)]:
                if kind=='cos' and not args.full:
                    continue
                for mode,row in enumerate(source[kind]):
                    pos=mode*args.repeat+offset
                    if 0<=pos<len(coeff) and mode*args.repeat<=args.modes:
                        retained=min(len(row),args.degree)
                        coeff[pos,:retained]=row[:retained]
        else:
            distance=(1-np.abs(self.nodes))/2
            roll=(1-np.exp(-distance/(self.base*.16)))**2
            profiles=np.zeros((args.modes,len(distance)))
            profiles[0]=roll
            for mode in range(2,args.modes+1):
                radius=self.base*.16/mode
                ratio=distance/radius
                profiles[mode-1]=args.noise*np.random.randn()*ratio**2*np.exp(-ratio)/mode
                if mode==abs(args.branch):
                    profiles[mode-1]+=np.sign(args.branch)*args.amplitude*ratio**2*np.exp(-ratio)/mode
                if mode%2==0:
                    profiles[mode-1]*=np.sign(self.nodes)
            coeff[:args.modes]=np.linalg.lstsq(self.values,profiles.T,rcond=None)[0].T
        vector=(self.root@coeff[...,None])[...,0][self.mask]
        vector/=np.linalg.norm(vector)
        if source and args.noise:
            vector+=args.noise*np.random.randn(len(vector))/np.sqrt(len(vector))
        return np.r_[vector,0.]

    def evaluate(self,vector,save=False):
        args=self.args
        length=self.base*np.exp(vector[-1]*args.rate)
        white=np.zeros(self.mask.shape)
        white[self.mask]=vector[:-1]
        coeff=(self.inv@white[...,None])[...,0]
        if save:
            sine=np.vstack((np.zeros(args.degree),coeff[:args.modes]))
            cosine=coeff[args.modes:] if args.full else np.zeros_like(sine)
            Path(args.out).write_text(json.dumps(dict(Lx=length,sin=sine.tolist(),cos=cosine.tolist())))
            return
        wave=(2*np.pi*self.modes[:,None]/length)**2
        mass,slope,bend=[coeff@gram for gram in self.grams]
        weight=np.where(wave==0,1,.5)
        normal=weight*(bend+2*wave*slope+wave**2*mass)
        power=np.sum(normal*coeff)
        scale=args.pe/np.sqrt(power)
        corners=self.wall@(coeff.T*scale)@self.trig
        nu,grad,period=self.grid.solve(corners,length)
        radial=np.sum(grad*corners)/power
        period+=2*radial*np.sum(coeff*weight*wave*(slope+wave*mass))
        raw=(self.trig@grad.T)@self.wall*scale-radial*normal
        projected=(self.inv.transpose(0,2,1)@raw[...,None])[...,0]
        self.calls+=1
        if self.calls%25==1:
            print(self.calls,round(nu,6),round(length,7),round(time.time()-self.start,2),flush=True)
        return -np.log(nu),-np.r_[projected[self.mask],period*args.rate]/nu


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=Search.__doc__)
    for name,value in dict(width=32,depth=40,modes=12,degree=64,pe=1e6,stretch=5.,length=.08,
                           seed=0,noise=0.,rate=.8,steps=150,repeat=1,branch=0,amplitude=1.,cluster=0.,src='',out='trial.json').items():
        parser.add_argument('--'+name,type=type(value),default=value)
    for name in ('full','sym','test'):
        parser.add_argument('--'+name,action='store_true')
    args=parser.parse_args()
    np.random.seed(args.seed)
    source=json.loads(Path(args.src).read_text()) if args.src else None
    search=Search(args,source['Lx']*args.repeat if source else args.length)
    initial=search.initial(source)
    if args.test:
        direction=np.random.randn(len(initial))
        direction/=np.linalg.norm(direction)
        direction[-1]=.5
        exact=search.evaluate(initial)[1]@direction
        errors=[]
        for step in (.003,.001,.0003,.0001):
            values=[search.evaluate(initial+multiple*step*direction)[0] for multiple in (-2,-1,1,2)]
            error=abs(np.dot(values,[1,-8,8,-1])/(12*step)-exact)
            errors.append(error)
            print(f'step={step:g} derivative={exact:.14g} absolute_error={error:.3g}')
        if min(errors)>=1e-10:
            raise ArithmeticError('Directional derivative check failed')
    result=minimize(search.evaluate,initial,method='L-BFGS-B',jac=True,
                    options=dict(maxiter=args.steps,maxcor=25,ftol=1e-14,gtol=1e-9))
    print(result.message,np.exp(-result.fun),search.base*np.exp(result.x[-1]*args.rate),flush=True)
    search.evaluate(result.x,True)
