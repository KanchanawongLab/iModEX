"""Independent ray-rotation audit. Authors: LI HANGFENG, WANG WEI.

Run from the package folder: python audit/audit_vector.py
This reference uses Rodrigues rotations of transverse dipole radiation, direct
angular integration and analytic position gradients. It does not import the
production vector pupil or radial-calibration builder.
"""
import sys,json
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss
from threadpoolctl import threadpool_limits
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from engine import Engine,Settings,PHASE,GROUP,PORT

def covariance_sd(D,mu):
 A=D.reshape(len(D),-1)/np.sqrt(np.maximum(mu.ravel(),1e-12))
 norm=np.linalg.norm(A,axis=1);norm=np.where(norm>0,norm,1.)
 U,s,_=np.linalg.svd(A/norm[:,None],full_matrices=False)
 return np.sqrt(np.diag((U/s**2)@U.T))/norm

def rotation_pupil(n,target):
 """Rotate each ray onto its arm axis, after radiation projection."""
 v=np.cross(n,target);c=n@target
 K=np.zeros((len(n),3,3))
 K[:,0,1]=-v[:,2];K[:,0,2]=v[:,1]
 K[:,1,0]=v[:,2];K[:,1,2]=-v[:,0]
 K[:,2,0]=-v[:,1];K[:,2,1]=v[:,0]
 R=np.eye(3)+K+np.matmul(K,K)/(1+c[:,None,None])
 projection=np.eye(3)-n[:,:,None]*n[:,None,:]
 return np.matmul(R,projection)[:,:2,:]

class DirectReference:
 def __init__(self,n=1.52,na=1.33,nu=96,nphi=64):  # matches the production vector default
  self.k=2*np.pi*n/670
  q,w=leggauss(nu);umin=np.sqrt(max(0,1-(na/n)**2))
  u=umin+(q+1)*(1-umin)/2
  phi=2*np.pi*np.arange(nphi)/nphi
  self.u=np.repeat(u,nphi);self.co=np.tile(np.cos(phi),nu);self.si=np.tile(np.sin(phi),nu)
  self.st=np.sqrt(1-self.u**2)
  self.weight=np.repeat(w*(1-umin)/2*np.sqrt(u),nphi)/nphi
  self.Q=[]
  for sign in [1,-1]:
   rays=np.column_stack((self.st*self.co,self.st*self.si,sign*self.u))
   self.Q.append(rotation_pupil(rays,np.array([0.,0.,float(sign)])))
  q,w=leggauss(3);axis=(np.arange(21)-10)*71.11111111111111
  X,Y=np.meshgrid(axis,axis);ox,oy=np.meshgrid(q*71.11111111111111/2,q*71.11111111111111/2)
  self.X=(X[:,:,None]+ox.ravel()).ravel();self.Y=(Y[:,:,None]+oy.ravel()).ravel();self.pw=np.outer(w,w).ravel()/4
  self.na=na

 def fields(self,xyz):
  x,y,z=xyz;fields=[];grads=[]
  for arm,sign in enumerate([1,-1]):
   coeff=self.Q[arm].reshape(len(self.u),6)*self.weight[:,None]
   factors=np.column_stack((-1j*self.k*self.st*self.co,-1j*self.k*self.st*self.si,1j*sign*self.k*self.u))
   coeff=np.concatenate([coeff]+[coeff*factors[:,j,None] for j in range(3)],axis=1)
   E=[]
   for start in range(0,len(self.X),256):
    sl=slice(start,start+256)
    phase=self.k*((self.X[sl,None]-x)*self.st*self.co+(self.Y[sl,None]-y)*self.st*self.si+sign*z*self.u)
    E.append(np.exp(1j*phase)@coeff)
   allfields=np.concatenate(E).reshape(len(self.X),4,2,3)
   fields.append(allfields[:,0]);grads.append(allfields[:,1:].transpose(1,0,2,3))
  return np.array(fields),np.array(grads)

 def signal_gradient(self,xyz,N=1000,relay=None,transverse_only=False,illicit_pz_flip=False):
  E,dE=self.fields(xyz)
  if transverse_only:E[:,:,:,2]=0;dE[:,:,:,:,2]=0
  if illicit_pz_flip:E[1,:,:,2]*=-1;dE[1,:,:,:,2]*=-1
  if relay is not None:
   E[1]=np.einsum('ab,pbd->pad',relay,E[1]);dE[1]=np.einsum('ab,jpbd->jpad',relay,dE[1])
  ports=[];dp=[]
  for phase in [0,np.pi,np.pi/2,3*np.pi/2]:
   F=E[1]+np.exp(1j*phase)*E[0];dF=dE[1]+np.exp(1j*phase)*dE[0]
   I=(abs(F)**2).sum((1,2))/3;dI=2*np.real(F.conj()[None]*dF).sum((2,3))/3
   ports.append((I.reshape(441,9)*self.pw).sum(1).reshape(21,21))
   dp.append((dI.reshape(3,441,9)*self.pw).sum(2).reshape(3,21,21))
  p=np.array(ports);dp=np.array(dp).transpose(1,0,2,3)
  x,y,z=xyz;phase=2*np.pi/(640/(2*self.na))*np.where(GROUP==0,x,y)+PHASE
  w=(1+np.cos(phase))/2
  raw=p[PORT]*w[:,None,None];dr=dp[:,PORT]*w[None,:,None,None]
  for j in range(2):dr[j]+=p[PORT]*(-np.pi/(640/(2*self.na))*np.sin(phase)*(GROUP==j))[:,None,None]
  total=raw.sum();dtotal=dr.sum((1,2,3))
  return N*raw/total,N*(dr/total-raw[None]*dtotal[:,None,None,None]/total**2),p,E

def main():
 threadpool_limits(2);out={};ref=DirectReference()
 # Independent matrix identities, before any PSF integration.
 u=ref.u;c=ref.co;s=ref.si;t=ref.st
 explicit=np.empty_like(ref.Q[0]);explicit[:,0,0]=u*c*c+s*s;explicit[:,0,1]=(u-1)*c*s;explicit[:,0,2]=-t*c
 explicit[:,1,0]=(u-1)*c*s;explicit[:,1,1]=u*s*s+c*c;explicit[:,1,2]=-t*s
 out['ray_rotation_vs_explicit_upper_max_error']=float(abs(ref.Q[0]-explicit).max())
 out['opposed_arm_pz_sign_max_error']=float(abs(ref.Q[1]-ref.Q[0]*np.array([1,1,-1])).max())
 for z in [0.,37.4]:
  print('Direct reference at z',z,flush=True)
  xyz=[17.,23.,z];S,D,p,E=ref.signal_gradient(xyz);engine=Engine(Settings(model='vector'))
  numerical=np.array([(engine.signal(np.array(xyz)+np.eye(3)[j]*.1)-engine.signal(np.array(xyz)-np.eye(3)[j]*.1))/.2 for j in range(3)])
  key='z_'+str(z);out[key]={
   'max_normalized_pixel_error':float(abs(S-engine.signal(xyz)).max()/1000),
   'gradient_relative_L2_xyz':(np.linalg.norm((D-numerical).reshape(3,-1),axis=1)/np.linalg.norm(D.reshape(3,-1),axis=1)).tolist()}
  for B in [0,.1,10,50]:
   derivatives=np.concatenate((D,(S/1000)[None],np.full_like(S,1/12)[None]))
   direct=covariance_sd(derivatives,S+B/12)[:3]
   out[key]['B_'+str(B)]={'direct_analytic_sd_nm':direct.tolist(),'production_sd_nm':engine.crlb(xyz).tolist() if B==50 else Engine(Settings(model='vector',background=B)).crlb(xyz).tolist()}
  if z==0:
   I=((abs(E[0])**2).sum(1).reshape(441,9,3)*ref.pw[None,:,None]).sum((0,1))
   out['focus_source_dipole_energy_fractions']=(I/I.sum()).tolist()
   out['focus_integrated_phase_visibility']=float(abs(p[0].sum()-p[1].sum())/(p[0].sum()+p[1].sum()))
   fields,derivs=ref.fields(xyz)
   def integrate(a):return (a.reshape(441,9)*ref.pw).sum()
   cross=np.sum(fields[1].conj()*fields[0],axis=(1,2))/3
   dcross=np.sum(derivs[1,2].conj()*fields[0]+fields[1].conj()*derivs[0,2],axis=(1,2))/3
   out['focus_integrated_phase_slope_rad_per_nm']=float(np.imag(integrate(dcross)/integrate(cross)))
 for name,kwargs in [('isotropic',{}),('transverse_dipoles_only',{'transverse_only':True}),('delete_pz_sign_NOT_a_fix',{'illicit_pz_flip':True}),('relative_half_wave_control',{'relay':np.diag([1,-1])})]:
  print('Ablation',name,flush=True);S,D,p,E=ref.signal_gradient([17.,23.,0.],**kwargs)
  out[name]={str(B):covariance_sd(np.concatenate((D,(S/1000)[None],np.full_like(S,1/12)[None])),S+B/12)[:3].tolist() for B in [.1,10,50]}
 # Scalar controls with the SAME angular quadrature and finite-pixel integration.
 # These isolate scalar/vector physics and the propagation index; no fitted factors.
 for index in [1.33,1.52]:
  print('Scalar optical control n',index,flush=True)
  scalar=DirectReference(n=index)
  for q in scalar.Q:q[:]=0;q[:,0,0]=1
  S,D,_,_=scalar.signal_gradient([17.,23.,0.])
  out['scalar_same_integrator_n_'+str(index)]={str(B):covariance_sd(np.concatenate((D,(S/1000)[None],np.full_like(S,1/12)[None])),S+B/12)[:3].tolist() for B in [.1,10,50]}
 assert out['ray_rotation_vs_explicit_upper_max_error']<1e-12
 assert out['opposed_arm_pz_sign_max_error']<1e-12
 for key in ['z_0.0','z_37.4']:
  assert out[key]['max_normalized_pixel_error']<1e-8
  assert max(out[key]['gradient_relative_L2_xyz'])<1e-5
  for B in [0,.1,10,50]:
   item=out[key]['B_'+str(B)]
   assert np.allclose(item['direct_analytic_sd_nm'],item['production_sd_nm'],rtol=1e-4)
 # A common lossless polarization transformation must leave summed intensity unchanged.
 E,_=ref.fields([17.,23.,37.4]);J=np.array([[1,1j],[1j,1]])/np.sqrt(2)
 mapped=np.einsum('ab,upbd->upad',J,E)
 intensity=lambda F:np.sum(abs(F[1]+np.exp(.73j)*F[0])**2,axis=(1,2))
 out['common_unitary_relative_intensity_error']=float(np.max(abs(intensity(mapped)-intensity(E)))/np.max(intensity(E)))
 assert out['common_unitary_relative_intensity_error']<1e-12
 from engine import merges
 for z in [-300.,0.,300.]:
  e=Engine(Settings(model='vector'));sig=e.signal([17.,23.,z]);p=e.ports([z],17,23)[0]
  assert np.isclose(sig.sum(),1000)
  assert np.allclose(p[0]+p[1],p[2]+p[3],rtol=1e-12,atol=1e-12)
  six,four=merges(sig);assert np.isclose(six.sum(),sig.sum()) and np.isclose(four.sum(),sig.sum())
  for B in [0,.1,10,50]:assert np.isfinite(Engine(Settings(model='vector',background=B)).crlb([17.,23.,z])).all()
 out['assertions_passed']=True
 (ROOT/'audit'/'vector_audit_results.json').write_text(json.dumps(out,indent=2),encoding='utf-8');print(json.dumps(out,indent=2))

if __name__=='__main__':main()
