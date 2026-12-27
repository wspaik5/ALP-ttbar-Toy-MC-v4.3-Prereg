set -eu
cd "$(dirname "$0")"
python -m pip install numpy==2.3.5 geant4-pybind==0.1.4
echo y | python -c 'import geant4_pybind as g; print(g.G4Version)'
echo n | python test17.py
echo n | python conv17.py
