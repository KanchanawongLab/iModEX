# Authors: LI HANGFENG, WANG WEI
"""PSF-only vector Debye renderer. This module contains NO spatial derivatives.
Independent xyz gradients are obtained from displaced rendered PSFs by the driver.
All lengths nm. Isotropic emitters: sum intensities of three source dipoles AFTER
same-dipole coherent two-objective combination; two camera polarizations retained.
Vector pupils follow Q.Li thesis Eq3.10-3.16 in a matched homogeneous medium.
"""
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import jv
PHASES=np.array([-2*np.pi/3,0.,2*np.pi/3]);PORTS=np.array([0.,np.pi,np.pi/2,3*np.pi/2])
class VectorPSF:
 def __init__(self,c):
  self.c=c;self.n=c['index'];self.na=c['numerical_aperture'];self.k=2*np.pi*self.n/c['emission_wavelength_nm'];self.kxy=2*np.pi*self.na/c['excitation_wavelength_nm'];self.kzex=2*np.pi*self.n/c['excitation_wavelength_nm'];self.npix=c['roi_pixels'];self.pixel=c['pixel_nm'];self.N=c['photons'];self.B=c['background_total_per_registered_pixel']
  t,w=leggauss(c['angular_nodes_u']);umin=np.sqrt(max(0,1-(self.na/self.n)**2));self.u=umin+(t+1)*(1-umin)/2;self.weights=w*(1-umin)/2*np.sqrt(self.u);self.kr=self.k*np.sqrt(1-self.u*self.u);self.phi=np.arange(c['angular_nodes_phi'])*2*np.pi/c['angular_nodes_phi'];self.maxm=c['max_harmonic'];self.coeff={};self.coords={}
  # Registered common-camera coordinates, ideal unit relative Jones mapping.
  # Q_lower = Q_upper @ diag(1,1,-1). The source pz sign is a
  # coordinate consequence of opposed collection, not an optional loss factor.
  # A real relay must specify pupil parity and polarization transport separately.
  u=self.u[:,None];s=np.sqrt(1-u*u);co=np.cos(self.phi)[None,:];si=np.sin(self.phi)[None,:]
  self.Q={}
  for arm,sign in [('upper',-1),('lower',1)]:
   Q=np.empty((len(self.u),len(self.phi),2,3));Q[:,:,0,0]=u*co*co+si*si;Q[:,:,0,1]=(u-1)*co*si;Q[:,:,0,2]=sign*s*co;Q[:,:,1,0]=(u-1)*co*si;Q[:,:,1,1]=u*si*si+co*co;Q[:,:,1,2]=sign*s*si;self.Q[arm]=Q
 def coordinate_grid(self,x,y):
  key=(float(x),float(y))
  if key not in self.coords:
   q,w=leggauss(self.c['pixel_quadrature_nodes']);cent=(np.arange(self.npix)-self.npix//2)*self.pixel;X,Y=np.meshgrid(cent-x,cent-y);ox,oy=np.meshgrid(q*self.pixel/2,q*self.pixel/2);xx=(X[:,:,None]+ox.ravel()).ravel();yy=(Y[:,:,None]+oy.ravel()).ravel();r,iv=np.unique(np.round(np.hypot(xx,yy),11),return_inverse=True);self.coords[key]=(r,iv,np.arctan2(yy,xx),np.outer(w,w).ravel()/4)
  return self.coords[key]
 def pupil_coefficients(self,arm,astig):
  key=(arm,float(astig))
  if key not in self.coeff:
   rho2=(1-self.u*self.u)/(self.na/self.n)**2;phase=np.exp(1j*astig*rho2[:,None]*np.cos(2*self.phi)[None,:]);F=np.fft.fft(self.Q[arm]*phase[:,:,None,None],axis=1)/len(self.phi);self.coeff[key]={m:F[:,m%len(self.phi)].reshape(len(self.u),6) for m in range(-self.maxm,self.maxm+1)}
  return self.coeff[key]
 def field(self,x,y,z,arm='upper',astig=0.):
  z=np.asarray(z,float);r,iv,angle,_=self.coordinate_grid(x,y);coeff=self.pupil_coefficients(arm,astig);sign=1 if arm=='upper' else -1;Z=np.exp(1j*sign*self.k*self.u[:,None]*z[None,:]);out=np.zeros((len(z),len(iv),6),complex)
  for m,C in coeff.items():
   active=np.flatnonzero(abs(C).max(0)>1e-12)
   if not len(active):continue
   J=jv(abs(m),r[:,None]*self.kr[None,:]);J*=(-1)**abs(m) if m<0 else 1
   A=self.weights[:,None,None]*Z[:,:,None]*C[:,None,active];V=(J@A.reshape(len(self.u),-1)).reshape(len(r),len(z),len(active))[iv];V=np.moveaxis(V*((1j)**m*np.exp(1j*m*angle))[:,None,None],0,1);out[:,:,active]+=V
  return out.reshape(len(z),len(iv),2,3)
 def intensity_pixels(self,E,x,y):
  I=np.sum(abs(E)**2,axis=(-1,-2))/3;q=self.c['pixel_quadrature_nodes'];return (I.reshape(len(E),self.npix,self.npix,q*q)*self.coordinate_grid(x,y)[-1]).sum(-1)
 def normalize_group(self,raw,photons):
  return photons*raw/raw.sum((1,2,3))[:,None,None,None]
 def excitation(self,dim,x,y,z):
  # Two TE-polarized plane waves; intensity average over isotropic absorption.
  pos=[np.full_like(z,x),np.full_like(z,y),z][dim];k=[self.kxy,self.kxy,self.kzex][dim];pol=np.eye(3)[[1,0,0][dim]];wave=(np.exp(-1j*k*pos[:,None])+np.exp(1j*(k*pos[:,None]+PHASES)))/np.sqrt(2);E=wave[:,:,None]*pol;return np.sum(abs(E)**2,-1)/3
 def render(self,x,y,z,mode='interferometric'):
  z=np.asarray(z,float)
  if mode=='astigmatism':
   E=self.field(x,y,z,'upper',self.c['astigmatism_edge_phase_rad']);I=self.intensity_pixels(E,x,y);return {'Astigmatism':self.normalize_group(I[:,None],self.N)}
  upper=self.field(x,y,z,'upper');lower=self.field(x,y,z,'lower');U=self.intensity_pixels(upper,x,y);P=np.array([self.intensity_pixels(lower+np.exp(1j*phase)*upper,x,y) for phase in PORTS]).transpose(1,0,2,3)
  out={'4Pi':self.normalize_group(P,self.N),'coarse_PSF':self.normalize_group(U[:,None],self.N)};im=[];rose=[]
  for dim,ports in [(0,[0,1]),(1,[2,3])]:
   w=self.excitation(dim,x,y,z);raw=np.array([w[:,i,None,None]*P[:,port] for i in range(3) for port in ports]).transpose(1,0,2,3);im.append(self.normalize_group(raw,self.N/2))
  out['iModEx']=np.concatenate(im,axis=1)
  for dim in range(3):
   w=self.excitation(dim,x,y,z);raw=w[:,:,None,None]*U[:,None];rose.append(self.normalize_group(raw,self.N/3))
  out['ROSE-3D']=np.concatenate(rose,axis=1)
  return out
 def add_background(self,signal):return signal+self.B/signal.shape[1]
