import numpy as np, geant4_pybind as g
box=g.G4Box('plane',100.,100.,0.1)
v=g.G4ThreeVector
o=v(0.,0.,-10.1)
m=17.; q=np.sqrt((m/2)**2-.51099895**2)
for E in [1000,5000,10000]:
 c=np.random.default_rng(172512).uniform(-1,1,100000)
 t=q*np.sqrt(1-c*c)
 z=np.sqrt(E*E-m*m)/2
 a,b=z+E/m*q*c,z-E/m*q*c
 def hit(x,y):
  d=v(x,0.,y).unit()
  return box.DistanceToIn(o,d)*d.x
 dist=np.array([hit(x,y)-hit(-x,w) for x,y,w in zip(t,a,b)])
 print(E,np.median(dist)*1000,np.max(abs(dist-10*t*(1/a+1/b))))
