import sys
import numpy as np
from pyscf import gto
from vstr.nmode.mol import Molecule
from vstr.utils import constants
from vstr.examples.potentials.h2o_n.h2o_n_pot import calc_h2o_n_pot
from vstr.vhci.vhci import NModeVHCI

A2B = 1.88973

if __name__ == "__main__":
    geomfile = sys.argv[1]

    def potential_cart(coords):
        return calc_h2o_n_pot(coords)[0]
    
    pymol = gto.M()
    pymol.fromfile(geomfile)
    pymol.build()

    x0 = np.asarray([a[1] for a in pymol._atom])
    atom_label = [a[0] for a in pymol._atom]
    mass = pymol.atom_mass_list(isotope_avg=True) * constants.AMU_TO_ME
    natoms = x0.shape[0]

    mol = Molecule(potential_cart, natoms, mass, Order = 3, ngridpts=8, atom_label=atom_label)
    mol.IntsFile = "./ints.h5"
    mol.doSaveIntsOTF = True
    mol.ReadInt = True
    mol.ReadGeom = True

    mol.kernel(x0=x0)

    mvhci = NModeVHCI(mol, NStates = 10)
    mvhci.eps1 = 1
    mvhci.kernel()
