# Authors: LI HANGFENG, WANG WEI
"""Self-contained iModEx scalar/vector forward simulation and measured-image MLE.

Models
  scalar : same pupil, per-position N normalization, N/B as nuisance.
  vector : vector Debye model; medium index and NA are user settings.

Canonical order: X1(0,pi), X2(0,pi), X3(0,pi),
Y1(pi/2,3pi/2), Y2(...), Y3(...).
Total signal is renormalized at EACH candidate xyz. B means sum12 per pixel.
All position derivatives are central differences of rendered mean images.
No true z, true xy, N or B is passed to the localization routine.
"""
from pathlib import Path
from dataclasses import dataclass,asdict
import json
import numpy as np
from scipy.optimize import minimize,minimize_scalar
from scipy.signal import find_peaks
from scipy.special import ndtr
from radial_vector import RadialVector
from scalar_source import SourcePSF
ROOT=Path(__file__).resolve().parent
PORT=np.array([0,1,0,1,0,1,2,3,2,3,2,3])
GROUP=np.repeat([0,1],6)
PHASE=np.tile(np.repeat([-2*np.pi/3,0,2*np.pi/3],2),2)
XY_IDS=np.arange(12).reshape(6,2)
Z_IDS=np.array([[0,2,4],[1,3,5],[6,8,10],[7,9,11]])

PIXEL_DEFAULT=16e3/112.5/2   # 71.11 nm: 16 um camera pixel, 112.5x magnification, 2x2 binning
ROI=21
ZERO_B_EPS=.02          # nm; half-width used for the B = 0 limiting Fisher matrix

@dataclass
class Settings:
    model:str='vector'
    photons:float=1000.
    background:float=50.
    x:float=17.
    y:float=23.
    z:float=0.
    poisson:bool=True
    m:float=1.
    visibility:float=1.
    period:float|None=None   # excitation fringe period (nm); None -> 640/(2*NA)
    phase_origin:float=0.
    z_min:float=-300.
    z_max:float=300.
    z_step:float=20.
    trials:int=300
    seed:int=20261206
    na:float=1.33
    index:float=1.52
    pixel_nm:float=PIXEL_DEFAULT   # camera pixel size in sample space (nm)

    def excitation_period(self):
        """Lateral excitation fringe period. The two excitation beams use the
        objective's full NA, so the period follows the model's NA: the vector
        NA setting, or 1.33 for the scalar model (whose pupil is fixed)."""
        if self.period is not None:return float(self.period)
        return 640/(2*(self.na if self.model=='vector' else 1.33))

    def validate(self):
        if self.model not in ['vector','scalar']:raise ValueError('Unknown model')
        if self.model=='vector' and not 0<self.na<self.index:
            raise ValueError('Vector model needs 0 < NA < medium index. NA = n means a 90 degree collection half-angle, which no objective provides; '
                             'use e.g. n = 1.52, NA = 1.33 (same aperture as the scalar model) or water n = 1.33, NA <= 1.27.')
        if self.photons<=0 or self.background<0:raise ValueError('Signal photons must be positive; background must be nonnegative.')
        if max(abs(self.x),abs(self.y))>75 or abs(self.z)>300:raise ValueError('Calibration supports x/y within +/-75 nm and z within +/-300 nm.')
        if not (-300<=self.z_min<=self.z_max<=300) or self.z_step<=0:raise ValueError('The scan must stay within [-300, 300] nm with a positive step.')
        if not 0<=self.m<=1 or not 0<=self.visibility<=1 or (self.period is not None and self.period<=0):raise ValueError('Modulation depth and visibility must lie in [0, 1]; period must be positive.')
        if self.trials<2:raise ValueError('Monte Carlo trials must be at least 2.')
        if abs(self.pixel_nm-PIXEL_DEFAULT)<.01:self.pixel_nm=PIXEL_DEFAULT   # 71.11 in the UI means the default
        if not 20<=self.pixel_nm<=250:raise ValueError('Pixel size must lie between 20 and 250 nm (sample space).')

def merges(images):
    x=np.asarray(images,float)
    if x.shape!=(12,21,21):raise ValueError('Expected12x21x21')
    return x[XY_IDS].sum(1),x[Z_IDS].sum(1)

class Engine:
    def __init__(self,s):
        s.validate();self.s=s;self.period=s.excitation_period()
        if s.model=='vector':
            self.description=f'Vector Debye model; fast freely rotating dipoles; n={s.index:g}, NA={s.na:g} (half-angle {np.degrees(np.arcsin(s.na/s.index)):.1f} deg); excitation period {self.period:.2f} nm; pixel {s.pixel_nm:.2f} nm; two camera polarizations summed; 3x3 pixel integration.'
            # radial table must cover the ROI corner plus the largest lateral offset (100 nm)
            rmax=max(1300.,float(np.ceil((np.sqrt(2)*(ROI//2+.5)*s.pixel_nm+160)/100)*100))
            c=dict(index=float(s.index),numerical_aperture=float(s.na),emission_wavelength_nm=670.,angular_nodes_u=128,angular_nodes_phi=128,max_harmonic=4,pixel_quadrature_nodes=3,roi_pixels=ROI,pixel_nm=float(s.pixel_nm),radial_max_nm=rmax)
            self.renderer=RadialVector(c)
        else:
            self.description=f'Original MATLAB-derived scalar pupil; propagation index 1.52; NA 1.33; excitation period {self.period:.2f} nm; pixel {s.pixel_nm:.2f} nm; point sampling; per-position N normalization; N/B nuisance.'
            default=abs(s.pixel_nm-PIXEL_DEFAULT)<1e-9
            self.renderer=SourcePSF(phase_origin=s.phase_origin,optics=None if default else dict(pixel_nm=float(s.pixel_nm)))

    def ports(self,z,x,y):
        zz=np.atleast_1d(z).astype(float)
        if self.s.model=='vector':p=self.renderer.ports(zz,float(x),float(y)).astype(float)
        else:p=np.array([self.renderer.raw('4Pi',[x,y,float(v)]) for v in zz]).reshape(len(zz),4,-1)
        # Loss of coherence: keep each complementary-pair incoherent envelope.
        v=self.s.visibility;incoh=(p[:,0]+p[:,1])/2
        return np.maximum(v*p+(1-v)*incoh[:,None,:],0)

    def signal(self,xyz,N=None):
        x,y,z=map(float,xyz);p=self.ports([z],x,y)[0].reshape(4,21,21)
        phase=2*np.pi/self.period*np.where(GROUP==0,x,y)+PHASE+self.s.phase_origin
        w=(1+self.s.m*np.cos(phase))/2
        raw=p[PORT]*w[:,None,None];total=raw.sum()
        if total<=0:raise ValueError('No nonzero signal to normalize')
        return (self.s.photons if N is None else N)*raw/total

    def mean(self,xyz,N=None,B=None):return self.signal(xyz,N)+ (self.s.background if B is None else B)/12
    def observation(self,xyz,rng):
        mu=self.mean(xyz);return rng.poisson(mu).astype(float) if self.s.poisson else mu

    def optical_diagnostics(self,xyz):
        """Contrast of detected light, distinct from the coherence multiplier V."""
        p=self.ports([xyz[2]],xyz[0],xyz[1])[0]
        envelope=(p[0]+p[1])/2
        modulation=(p[0]-p[1])/2+1j*(p[3]-p[2])/2
        total=max(float(envelope.sum()),1e-30)
        return dict(model=self.s.model,
                    integrated_phase_scan_visibility=float(abs(modulation.sum())/total),
                    intensity_weighted_pixel_visibility=float(abs(modulation).sum()/total),
                    extra_coherence_multiplier=self.s.visibility,
                    relative_Jones_matrix='identity (assumed, not instrument-calibrated)',
                    vector_pupil_mapping='Q_lower = Q_upper @ diag(1,1,-1)',
                    camera_field_convention='E_lower + exp(i*psi)*E_upper',
                    scalar_propagation_index=1.52,vector_medium_index=self.s.index,NA=self.s.na if self.s.model=='vector' else 1.33)

    def _rows(self,t,h):
        """Noise-whitened score rows (x,y,z,N,B) for the nuisance-parameter bound."""
        S=self.signal(t);mu=S+self.s.background/12;D=[]
        for j in range(3):
            offset=np.eye(3)[j]*h;D.append((self.signal(t+offset)-self.signal(t-offset))/(2*h))
        D.extend([S/self.s.photons,np.ones_like(S)/12]);D=np.array(D).reshape(5,-1)
        return D/np.sqrt(np.maximum(mu.ravel(),1e-12))[None,:]

    @staticmethod
    def _invert(A,n_report=3):
        # Whiten and equilibrate EACH parameter before rank assessment. At zero
        # background, dark pixels give the background score an enormous norm.
        norms=np.linalg.norm(A,axis=1)
        scale=np.where(norms>0,norms,1.)
        U,singular,_=np.linalg.svd(A/scale[:,None],full_matrices=False)
        good=singular>max(singular[0]*1e-10,1e-14)
        covariance=(U[:,good]/singular[good]**2)@U[:,good].T
        sd=np.sqrt(np.maximum(0,np.diag(covariance)))/scale
        sd[(U[:,~good]**2).sum(1)>1e-10]=np.inf
        return sd[:n_report]

    def crlb(self,xyz,h=.1):
        t=np.asarray(xyz,float)
        if self.s.background>0:return self._invert(self._rows(t,h))
        # B = 0: a perfectly dark channel at an exact interference or excitation
        # null gives a 0/0 score term (nonregular point). Report the regular
        # zero-background limit: the Fisher matrix averaged over the 8 corners
        # (+/-eps, +/-eps, +/-eps). Every corner is off an exact x, y or z null
        # (a scalar z = 0 null darkens a whole port for all x, y), so each term
        # is regular. Away from nulls this equals the pointwise value to O(eps^2).
        corners=np.array([[a,b,c] for a in (-1,1) for b in (-1,1) for c in (-1,1)],float)*ZERO_B_EPS
        A=np.concatenate([self._rows(t+o,h) for o in corners],axis=1)/np.sqrt(len(corners))
        return self._invert(A)

def nll(data,mu):
    mu=np.maximum(np.asarray(mu,float),1e-20);d=np.asarray(data,float);positive=d>0;u=(mu[positive]-d[positive])/d[positive]
    terms=np.empty_like(u);near=abs(u)<.5
    terms[near]=d[positive][near]*(u[near]-np.log1p(u[near]))
    dp=d[positive][~near];mp=mu[positive][~near]
    terms[~near]=mp-dp+dp*(np.log(dp)-np.log(mp))
    value=float(terms.sum()+mu[~positive].sum())
    return value,1-d/mu

class Localizer:
    """Grouped Gaussian/fringe xy and global z initialization, then joint MLE.
    The initializer uses observed images only; support[-330,330]nm fixed for all.
    Up to three distinct global-z candidates seed final matched 12-channel fits.
    """
    def __init__(self,engine):
        self.engine=engine;self.s=engine.s;self.pix=float(engine.s.pixel_nm);self.axis=(np.arange(ROI)-ROI//2)*self.pix;self.X,self.Y=np.meshgrid(self.axis,self.axis)
    def gaussian(self,x,y,sig):
        if self.s.model=='scalar':
            G=np.exp(-((self.X-x)**2+(self.Y-y)**2)/(2*sig**2));D=np.array([G*(self.X-x)/sig**2,G*(self.Y-y)/sig**2,G*((self.X-x)**2+(self.Y-y)**2)/sig**2])
        else:
            def one(p):
                lo=(self.axis-self.pix/2-p)/sig;hi=(self.axis+self.pix/2-p)/sig;a=np.exp(-lo*lo/2)/np.sqrt(2*np.pi);b=np.exp(-hi*hi/2)/np.sqrt(2*np.pi)
                return ndtr(hi)-ndtr(lo),(a-b)/sig,lo*a-hi*b
            gx,dx,sx=one(x);gy,dy,sy=one(y);G=np.outer(gy,gx);D=np.array([np.outer(gy,dx),np.outer(dy,gx),np.outer(sy,gx)+np.outer(gy,sx)])
        total=G.sum();D=(D-G[None]*D.sum((1,2))[:,None,None]/total)/total;return G/total,D

    def coarse(self,image):
        border=np.r_[image[:2].ravel(),image[-2:].ravel(),image[2:-2,:2].ravel(),image[2:-2,-2:].ravel()];bg=max(.01,float(np.median(border)));nn=max(20.,image.sum()-441*bg)
        w=np.maximum(image-bg,0);den=max(w.sum(),1e-9);x=np.clip((w*self.X).sum()/den,-75,75);y=np.clip((w*self.Y).sum()/den,-75,75)
        q=np.r_[x,y,np.log([120,nn,bg])]
        def fun(v):
            sig,N,B=np.exp(v[2:]);G,D=self.gaussian(*v[:2],sig);mu=N*G+B;value,score=nll(image,mu);J=np.array([N*D[0],N*D[1],N*D[2],N*G,np.full_like(G,B)])
            return value,np.einsum('aij,ij->a',J,score)
        opt=minimize(fun,q,jac=True,method='L-BFGS-B',bounds=[(-100,100)]*2+[(np.log(45),np.log(450)),(0,np.log(1e6)),(np.log(1e-6),np.log(1e5))],options={'ftol':1e-12,'maxiter':180,'maxls':40})
        return np.r_[opt.x[:2],np.exp(opt.x[2:])],opt.success

    def fine(self,data,coarse):
        x,y,sigma,N,B=coarse;group=np.repeat([0,1],3);phase=np.tile([-2*np.pi/3,0,2*np.pi/3],2)+self.s.phase_origin;k=2*np.pi/self.engine.period
        def fun(q):
            x,y=q[:2];A=np.exp(q[2:4]);b=np.exp(q[4]);G,D=self.gaussian(x,y,sigma);ph=k*np.where(group==0,x,y)+phase;w=(1+self.s.m*np.cos(ph))/3;dw=-self.s.m*k*np.sin(ph)/3;flux=A[group]*w;mu=flux[:,None,None]*G+b;J=np.zeros((5,6,21,21))
            for axis in range(2):J[axis]=(A[group]*dw*(group==axis))[:,None,None]*G+flux[:,None,None]*D[axis];J[axis+2]=(flux*(group==axis))[:,None,None]*G
            J[4]=b;value,score=nll(data,mu);return value,np.einsum('acij,cij->a',J,score)
        half=self.engine.period/2;opt=minimize(fun,np.r_[x,y,np.log([max(N/2,1)]*2),np.log(max(B/6,1e-5))],jac=True,method='L-BFGS-B',bounds=[(max(-100,x-half),min(100,x+half)),(max(-100,y-half),min(100,y+half))]+[(-14,np.log(1e6))]*2+[(np.log(1e-6),np.log(1e5))],options={'ftol':1e-12,'maxiter':180,'maxls':40})
        return opt.x[:2],opt.success

    def axial(self,data,xy,coarse):
        d=data.reshape(4,-1);grid=np.arange(-330,330.01,10.)
        def shape(z):
            p=self.engine.ports(z,*xy);return p/np.maximum(p.sum((1,2),keepdims=True),1e-30)
        def profile(p,N0,B0,iterations=18):
            lead=p.shape[:-2];N=np.full(lead,max(N0,1.));B=np.full(lead,max(B0,.001))
            for _ in range(iterations):
                mu=np.maximum(N[...,None,None]*p+B[...,None,None]/4,1e-20);sc=d/mu-1;w=1/mu;gn=(sc*p).sum((-2,-1));gb=sc.sum((-2,-1))/4;hn=(w*p*p).sum((-2,-1));hb=(w*p).sum((-2,-1))/4;hbb=w.sum((-2,-1))/16;det=np.maximum(hn*hbb-hb*hb,1e-30);dn=(hbb*gn-hb*gb)/det;db=(hn*gb-hb*gn)/det;dn=np.clip(dn,-.5*N,.5*N);db=np.clip(db,-.5*B,.5*B);N=np.clip(N+dn,1e-4,1e6);B=np.clip(B+db,1e-6,1e5)
            mu=np.maximum(N[...,None,None]*p+B[...,None,None]/4,1e-20);v=(mu-d*np.log(mu)).sum((-2,-1));return v,N,B
        v,N,B=profile(shape(grid),*coarse[3:]);ids=np.unique(np.r_[0,len(grid)-1,find_peaks(-v)[0],np.argmin(v)]).astype(int);solutions=[]
        for j in ids:
            lo=max(-330,grid[j]-10);hi=min(330,grid[j]+10)
            opt=minimize_scalar(lambda z:float(profile(shape([z])[0],N[j],B[j],24)[0]),method='bounded',bounds=(lo,hi),options={'xatol':.01,'maxiter':40});p=shape([opt.x])[0]
            def fun(q):
                nn,bb=np.exp(q);value,score=nll(d,nn*p+bb/4);return value,np.r_[(score*p).sum()*nn,score.sum()*bb/4]
            nuisance=minimize(fun,np.log([N[j],B[j]]),jac=True,method='L-BFGS-B',bounds=[(-9,np.log(1e6)),(np.log(1e-6),np.log(1e5))],options={'ftol':1e-13,'maxiter':100,'maxls':40});solutions.append((float(nuisance.fun),float(opt.x),*np.exp(nuisance.x)))
        solutions.sort();best=solutions[0];other=[x[0] for x in solutions[1:] if abs(x[1]-best[1])>100];gap=min(other)-best[0] if other else np.inf
        return best[1],gap,np.array(solutions)

    def fit(self,images):
        six,four=merges(images);coarse,ok1=self.coarse(six.sum(0));xy,ok2=self.fine(six,coarse);z,gap,candidates=self.axial(four,xy,coarse)
        # The Gaussian/fringe xy fit is an initializer, not the physical vector
        # likelihood. Finish with matched 12-channel MLE so low-background
        # Gaussian shape mismatch is not mislabeled as localization noise.
        starts=[z]
        for candidate in candidates:
            if all(abs(candidate[1]-zz)>50 for zz in starts):starts.append(candidate[1])
            if len(starts)==3:break
        refined=[]
        for start in starts:
            def objective(q):
                xyz=q[:3];N,B=np.exp(q[3:]);signal=self.engine.signal(xyz,N)
                mu=signal+B/12;value,score=nll(images,mu)
                J=[]
                for j in range(3):
                    step=np.eye(3)[j]*.1
                    J.append((self.engine.signal(xyz+step,N)-self.engine.signal(xyz-step,N))/.2)
                J.extend([signal,np.full_like(signal,B/12)])
                return value,np.einsum('acij,cij->a',np.array(J),score)
            q0=np.r_[xy,start,np.log([max(coarse[3],1),max(coarse[4],1e-4)])]
            opt=minimize(objective,q0,jac=True,method='L-BFGS-B',bounds=[(-100,100),(-100,100),(max(-330,start-45),min(330,start+45)),(0,np.log(1e6)),(np.log(1e-8),np.log(1e5))],options={'ftol':1e-12,'gtol':1e-7,'maxiter':200,'maxls':40})
            refined.append((float(opt.fun),opt.x.copy(),bool(opt.success)))
        refined.sort(key=lambda item:item[0]);best=refined[0]
        others=[item[0] for item in refined[1:] if abs(item[1][2]-best[1][2])>100]
        gap=min(others)-best[0] if others else np.inf
        return dict(xyz=best[1][:3],coarse=coarse,gap=gap,ambiguous_cycle=gap<3,success_xy=bool(ok1 and ok2),success_joint=best[2],candidates=candidates,estimator='grouped initializer plus matched 12-channel joint MLE')

class Cancelled(Exception):pass
def precision_scan(s,monte_carlo=False,progress=None,cancel=None):
    e=Engine(s);f=Localizer(e) if monte_carlo else None;zs=np.arange(s.z_min,s.z_max+s.z_step*1e-7,s.z_step);curve=[];sd=[];bias=[];errors=[];gaps=[];counts=[];rng=np.random.default_rng(s.seed)
    for j,z in enumerate(zs):
        if cancel is not None and cancel.is_set():raise Cancelled()
        if not monte_carlo:curve.append(e.crlb([s.x,s.y,z]));counts.append(0)
        else:
            n=s.trials if s.poisson else 1;est=[];gg=[];mu=e.mean([s.x,s.y,z])
            for i in range(n):
                if cancel is not None and cancel.is_set():raise Cancelled()
                im=rng.poisson(mu) if s.poisson else mu;out=f.fit(im);est.append(out['xyz']);gg.append(out['gap'])
                if progress is not None:progress((j+(i+1)/n)/len(zs),f'z={z:g} nm, {i+1}/{n}')
            est=np.array(est);err=est-np.array([s.x,s.y,z]);curve.append(np.sqrt((err**2).mean(0)));bias.append(err.mean(0));sd.append(est.std(0,ddof=1) if n>1 else np.full(3,np.nan));counts.append(n);errors.append(err);gaps.append(np.array(gg))
        if progress is not None:progress((j+1)/len(zs),f'z={z:g} nm completed')
    return dict(z_nm=zs,values_nm=np.array(curve),metric='Monte Carlo RMSE' if monte_carlo and s.poisson else 'Deterministic absolute error' if monte_carlo else 'Poisson CRLB SD',sd_nm=np.array(sd),bias_nm=np.array(bias),errors_nm=np.array(errors),gap=np.array(gaps),repeats=np.array(counts),settings_json=json.dumps(asdict(s),ensure_ascii=False),model_description=e.description)


BACKGROUNDS=(0.,.5,1.,2.,5.,10.,20.,30.,50.,75.,100.)

def background_scan(s,backgrounds=BACKGROUNDS,progress=None,cancel=None):
    """iModEx CRLB versus background, for each z of the axial scan of s."""
    zs=np.arange(s.z_min,s.z_max+s.z_step*1e-7,s.z_step);B=np.asarray(backgrounds,float)
    imodex=np.zeros((len(B),len(zs),3))
    for a,b in enumerate(B):
        if cancel is not None and cancel.is_set():raise Cancelled()
        e=Engine(Settings(**{**asdict(s),'background':float(b)}))
        for k,z in enumerate(zs):imodex[a,k]=e.crlb([s.x,s.y,z])
        if progress is not None:progress((a+1)/len(B),f'B = {b:g} completed')
    return dict(background=B,z_nm=zs,imodex_nm=imodex,model=s.model,settings_json=json.dumps(asdict(s)))
