from geant4_pybind import *
class Detector(G4VUserDetectorConstruction):
 def Construct(self):
  mat=G4NistManager.Instance().FindOrBuildMaterial
  def layer(name,m,z,parent):
   lv=G4LogicalVolume(G4Box(name,20*mm if parent else 30*mm,20*mm if parent else 30*mm,z),mat(m),name)
   return G4PVPlacement(None,G4ThreeVector(),lv,name,parent,False,0)
  world=layer('world','G4_Galactic',30*mm,None)
  layer('silicon','G4_Si',0.1*mm,world.GetLogicalVolume())
  return world
class Gun(G4VUserPrimaryGeneratorAction):
 def __init__(self):
  super().__init__()
  self.g=G4ParticleGun(1)
  self.g.SetParticleDefinition(G4ParticleTable.GetParticleTable().FindParticle('gamma'))
  self.g.SetParticleEnergy(5*GeV)
  self.g.SetParticlePosition(G4ThreeVector(0,0,-10*mm))
  self.g.SetParticleMomentumDirection(G4ThreeVector(0,0,1))
 def GeneratePrimaries(self,e): self.g.GeneratePrimaryVertex(e)
class Step(G4UserSteppingAction):
 def UserSteppingAction(self,s):
  global count
  if s.GetTrack().GetTrackID()==1 and s.GetPreStepPoint().GetMaterial().GetName()=='G4_Si' and s.GetPostStepPoint().GetProcessDefinedStep().GetProcessName()=='conv': count+=1
count=0
G4Random.setTheSeed(172513)
r=G4RunManagerFactory.CreateRunManager(G4RunManagerType.Serial)
r.SetUserInitialization(Detector())
r.SetUserInitialization(FTFP_BERT())
r.SetUserAction(Gun())
r.SetUserAction(Step())
r.Initialize()
r.BeamOn(100000)
print('converted',count,flush=True)
