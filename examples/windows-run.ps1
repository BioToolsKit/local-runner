# Run from the repository root after installing the package and AutoDock Vina.
# Adjust this path to the actual location of vina.exe on your computer.
$env:BIOTOOLSKIT_VINA_BIN = "C:\Tools\AutoDock-Vina\vina.exe"

biotoolskit-runner check

# Inputs must already be prepared PDBQT files in this first milestone.
biotoolskit-runner dock `
  --receptor .\prepared_receptor.pdbqt `
  --ligand .\prepared_ligand.pdbqt `
  --center-x 10.0 --center-y 12.0 --center-z 8.0 `
  --size-x 20.0 --size-y 20.0 --size-z 20.0 `
  --cpu 4 --exhaustiveness 8 --num-modes 9
