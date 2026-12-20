import itertools
import importlib.util
import pathlib
import sys
import tempfile
import types
import unittest

import h5py
import numpy as np


REPO_ROOT = pathlib.Path(__file__).resolve().parents[1]
MOL_PATH = REPO_ROOT / "vstr" / "nmode" / "mol.py"


def load_mol_module():
    if "test_nmode_mol" in sys.modules:
        return sys.modules["test_nmode_mol"]

    vstr_pkg = types.ModuleType("vstr")
    vstr_pkg.__path__ = []
    sys.modules.setdefault("vstr", vstr_pkg)

    utils_pkg = types.ModuleType("vstr.utils")
    utils_pkg.__path__ = []
    init_funcs = types.ModuleType("vstr.utils.init_funcs")
    constants = types.ModuleType("vstr.utils.constants")
    constants.AU_TO_INVCM = 1.0
    constants.ANGSTROM_TO_AU = 1.0
    utils_pkg.init_funcs = init_funcs
    utils_pkg.constants = constants
    sys.modules["vstr.utils"] = utils_pkg
    sys.modules["vstr.utils.init_funcs"] = init_funcs
    sys.modules["vstr.utils.constants"] = constants

    ff_pkg = types.ModuleType("vstr.ff")
    ff_pkg.__path__ = []
    force_field = types.ModuleType("vstr.ff.force_field")
    force_field.ScaleFC_me = lambda *args, **kwargs: None
    sys.modules["vstr.ff"] = ff_pkg
    sys.modules["vstr.ff.force_field"] = force_field

    cpp_pkg = types.ModuleType("vstr.cpp_wrappers")
    cpp_pkg.__path__ = []
    vhci_jf_pkg = types.ModuleType("vstr.cpp_wrappers.vhci_jf")
    vhci_jf_pkg.__path__ = []
    vhci_mod = types.ModuleType("vstr.cpp_wrappers.vhci_jf.vhci_jf_functions")
    vhci_mod.VCISparseHamNMode = lambda *args, **kwargs: np.zeros((1, 1))
    sys.modules["vstr.cpp_wrappers"] = cpp_pkg
    sys.modules["vstr.cpp_wrappers.vhci_jf"] = vhci_jf_pkg
    sys.modules["vstr.cpp_wrappers.vhci_jf.vhci_jf_functions"] = vhci_mod

    spectra_pkg = types.ModuleType("vstr.spectra")
    spectra_pkg.__path__ = []
    dipole_mod = types.ModuleType("vstr.spectra.dipole")
    dipole_mod.GetDipole = lambda *args, **kwargs: 0.0
    sys.modules["vstr.spectra"] = spectra_pkg
    sys.modules["vstr.spectra.dipole"] = dipole_mod

    perf_utils = types.ModuleType("vstr.utils.perf_utils")

    class DummyTimer:
        def __init__(self, *args, **kwargs):
            return None

        def start(self, *args, **kwargs):
            return None

        def stop(self, *args, **kwargs):
            return None

    perf_utils.TIMER = DummyTimer
    sys.modules["vstr.utils.perf_utils"] = perf_utils

    sys.modules.setdefault("scipy", types.ModuleType("scipy"))
    sys.modules.setdefault("numdifftools", types.ModuleType("numdifftools"))
    sys.modules.setdefault("xfacpy", types.ModuleType("xfacpy"))

    pyscf_pkg = types.ModuleType("pyscf")
    pyscf_pkg.__path__ = []
    sys.modules["pyscf"] = pyscf_pkg
    sys.modules["pyscf.gto"] = types.ModuleType("pyscf.gto")
    sys.modules["pyscf.scf"] = types.ModuleType("pyscf.scf")
    sys.modules["pyscf.cc"] = types.ModuleType("pyscf.cc")

    spec = importlib.util.spec_from_file_location("test_nmode_mol", MOL_PATH)
    module = importlib.util.module_from_spec(spec)
    sys.modules["test_nmode_mol"] = module
    spec.loader.exec_module(module)
    return module


def per_mode_sym_tensor(order, ngridpts, seed):
    rng = np.random.RandomState(seed)
    coeff = rng.randn(order, ngridpts, ngridpts)
    vgrid = rng.randn(*([ngridpts] * order))
    if order == 1:
        return np.einsum("gp,g,gr->pr", coeff[0], vgrid, coeff[0])
    if order == 2:
        return np.einsum("gp,hq,gh,gr,hs->pqrs", coeff[0], coeff[1], vgrid, coeff[0], coeff[1])
    if order == 3:
        return np.einsum(
            "gp,hq,fr,ghf,gs,ht,fu->pqrstu",
            coeff[0], coeff[1], coeff[2], vgrid, coeff[0], coeff[1], coeff[2],
        )
    if order == 4:
        return np.einsum(
            "gp,hq,fr,es,ghfe,gt,hu,fv,ew->pqrstuvw",
            coeff[0], coeff[1], coeff[2], coeff[3], vgrid,
            coeff[0], coeff[1], coeff[2], coeff[3],
        )
    raise ValueError(order)


def pack_legacy_hermitian(tensor):
    order = tensor.ndim // 2
    nstates = tensor.shape[0] ** order
    matrix = np.reshape(np.asarray(tensor), (nstates, nstates))
    upper = np.triu_indices(nstates)
    return np.ascontiguousarray(matrix[upper])


class DummyNM:
    def __init__(self):
        self.x0 = np.zeros(3)
        self.V0 = 0.0
        self.mu0 = np.zeros(3)
        self.nm_coeff = np.eye(3)


class TestCompactNModeIntegralStorage(unittest.TestCase):
    def setUp(self):
        self.mod = load_mol_module()
        self.tmpdir = tempfile.TemporaryDirectory()
        self.ints_file = pathlib.Path(self.tmpdir.name) / "ints.h5"

    def tearDown(self):
        self.tmpdir.cleanup()

    def make_molecule(self):
        mol = self.mod.Molecule.__new__(self.mod.Molecule)
        mol.IntsFile = str(self.ints_file)
        mol.Order = 3
        mol.OrderPlus = None
        mol.Nm = 4
        mol.ngridpts = 3
        mol.use_onemode_states = True
        mol.doTCIResidual = False
        mol.nm = DummyNM()
        mol.Frequencies = np.array([1.0, 2.0, 3.0, 4.0])
        mol.onemode_coeff = [np.eye(mol.ngridpts) for _ in range(mol.Nm)]
        mol.onemode_eig = [np.arange(mol.ngridpts, dtype=float) for _ in range(mol.Nm)]

        mol.ints = [np.zeros((0,), dtype=float) for _ in range(5)]
        self.raw_ints = {}
        for order in range(1, mol.Order + 1):
            combos = list(itertools.combinations(range(mol.Nm), order))
            packed = np.empty((len(combos), self.mod._nmode_packed_size(order, mol.ngridpts)), dtype=float)
            for idx, modes in enumerate(combos):
                tensor = per_mode_sym_tensor(order, mol.ngridpts, 100 * order + idx)
                self.raw_ints[(order, modes)] = tensor
                packed[self.mod._nmode_mode_index(modes)] = self.mod._pack_nmode_integral(tensor)
            mol.ints[order - 1] = packed

        mol.dip_ints = [np.zeros((3, 0), dtype=float) for _ in range(5)]
        self.raw_dips = {}
        for order in range(1, mol.Order + 1):
            combos = list(itertools.combinations(range(mol.Nm), order))
            packed = np.empty((3, len(combos), self.mod._nmode_packed_size(order, mol.ngridpts)), dtype=float)
            for x in range(3):
                for idx, modes in enumerate(combos):
                    tensor = per_mode_sym_tensor(order, mol.ngridpts, 1000 + 200 * order + 20 * x + idx)
                    self.raw_dips[(order, x, modes)] = tensor
                    packed[x, self.mod._nmode_mode_index(modes)] = self.mod._pack_nmode_integral(tensor)
            mol.dip_ints[order - 1] = packed
        return mol

    def test_mode_index_bijection_strict_combinations(self):
        for nmodes in (4, 6):
            for order in range(1, min(nmodes, 5) + 1):
                combos = list(itertools.combinations(range(nmodes), order))
                indices = [self.mod._nmode_mode_index(c) for c in combos]
                self.assertEqual(sorted(indices), list(range(len(combos))))
        with self.assertRaises(ValueError):
            self.mod._nmode_mode_index((1, 1))
        with self.assertRaises(ValueError):
            self.mod._nmode_mode_index((2, 1))

    def test_per_mode_sym_pack_unpack_and_element_lookup(self):
        for order in (1, 2, 3, 4):
            ngridpts = 3 if order <= 3 else 2
            tensor = per_mode_sym_tensor(order, ngridpts, 42 + order)
            packed = self.mod._pack_nmode_integral(tensor)
            expected_size = (ngridpts * (ngridpts + 1) // 2) ** order
            self.assertEqual(packed.shape, (expected_size,))
            unpacked = self.mod._unpack_nmode_integral(packed, order, ngridpts)
            np.testing.assert_allclose(unpacked, tensor, atol=1e-13)

            arr = packed.reshape(1, -1)
            modes = tuple(range(order))
            for bra in itertools.product(range(ngridpts), repeat=order):
                for ket in itertools.product(range(ngridpts), repeat=order):
                    val = self.mod._get_nmode_element_from_packed(arr, order, modes, bra, ket, ngridpts)
                    self.assertAlmostEqual(val, tensor[bra + ket], places=12)

    def test_save_and_read_use_compact_per_mode_sym_storage(self):
        mol = self.make_molecule()
        mol.SaveIntegrals()

        with h5py.File(self.ints_file, "r") as handle:
            self.assertEqual(handle["ints"].attrs["storage"], "canonical_per_mode_sym_packed")
            self.assertEqual(sorted(handle["ints/1"].keys()), ["1", "2", "3", "4"])
            self.assertEqual(sorted(handle["ints/2"].keys()), ["1_2", "1_3", "1_4", "2_3", "2_4", "3_4"])
            self.assertEqual(sorted(handle["ints/3"].keys()), ["1_2_3", "1_2_4", "1_3_4", "2_3_4"])
            self.assertEqual(handle["ints/1/1"].shape, (6,))
            self.assertEqual(handle["ints/2/1_3"].shape, (36,))
            self.assertEqual(handle["ints/3/1_2_4"].shape, (216,))

        read_mol = self.make_molecule()
        read_mol.ints = [np.zeros((0,), dtype=float) for _ in range(5)]
        read_mol.ReadIntegralsAsArrays()

        np.testing.assert_allclose(read_mol.get_integral_tensor(2, (2, 0)), self.raw_ints[(2, (0, 2))].transpose(1, 0, 3, 2))
        np.testing.assert_allclose(read_mol.get_integral_tensor(3, (3, 0, 1)), self.raw_ints[(3, (0, 1, 3))].transpose(2, 0, 1, 5, 3, 4))
        self.assertAlmostEqual(
            read_mol.get_integral_element(3, (3, 0, 1), (2, 1, 0), (0, 2, 1)),
            self.raw_ints[(3, (0, 1, 3))][1, 0, 2, 2, 1, 0],
            places=12,
        )
        np.testing.assert_allclose(read_mol.get_integral_tensor(2, (1, 1)), np.zeros((3, 3, 3, 3)))

    def test_read_integrals_restores_permuted_dense_tensors(self):
        mol = self.make_molecule()
        mol.SaveIntegrals()

        read_mol = self.make_molecule()
        read_mol.ints = [np.zeros((0,), dtype=float) for _ in range(5)]
        read_mol.ReadIntegrals()

        expected_two_mode = np.transpose(self.raw_ints[(2, (0, 2))], (1, 0, 3, 2))
        expected_three_mode = np.transpose(self.raw_ints[(3, (0, 1, 3))], (2, 0, 1, 5, 3, 4))
        np.testing.assert_allclose(read_mol.ints[1][2, 0], expected_two_mode)
        np.testing.assert_allclose(read_mol.ints[2][3, 0, 1], expected_three_mode)
        np.testing.assert_allclose(read_mol.ints[1][1, 1], np.zeros((3, 3, 3, 3)))

    def test_read_legacy_hermitian_and_dense_formats(self):
        mol = self.make_molecule()
        with h5py.File(self.ints_file, "w") as handle:
            g = handle.create_group("ints")
            g1 = g.create_group("1")
            g2 = g.create_group("2")
            g3 = g.create_group("3")
            for i in range(mol.Nm):
                g1.create_dataset(str(i + 1), data=self.raw_ints[(1, (i,))])
            for i in range(mol.Nm):
                for j in range(i, mol.Nm):
                    data = self.raw_ints.get((2, (i, j)), np.zeros((mol.ngridpts,) * 4))
                    g2.create_dataset(f"{i + 1}_{j + 1}", data=pack_legacy_hermitian(data))
            for i in range(mol.Nm):
                for j in range(i, mol.Nm):
                    for k in range(j, mol.Nm):
                        data = self.raw_ints.get((3, (i, j, k)), np.zeros((mol.ngridpts,) * 6))
                        g3.create_dataset(f"{i + 1}_{j + 1}_{k + 1}", data=pack_legacy_hermitian(data))
            ec = handle.create_group("onemode_coeff")
            ee = handle.create_group("onemode_eig")
            for i in range(mol.Nm):
                ec.create_dataset(str(i + 1), data=mol.onemode_coeff[i])
                ee.create_dataset(str(i + 1), data=mol.onemode_eig[i])

        read_mol = self.make_molecule()
        read_mol.ints = [np.zeros((0,), dtype=float) for _ in range(5)]
        read_mol.ReadIntegralsAsArrays()
        for order in (1, 2, 3):
            np.testing.assert_allclose(read_mol.ints[order - 1], mol.ints[order - 1], atol=1e-13)

    def test_get_ints_uses_strict_canonical_tuples_and_packs_output(self):
        nm = types.SimpleNamespace(
            nmodes=4,
            freqs=np.ones(4),
            mol=types.SimpleNamespace(doSaveIntsOTF=False),
        )
        nmode = self.mod.NModePotential(nm)

        calls = {"2": 0, "3": 0}

        def potential_2mode(i, j, qi, qj):
            calls["2"] += 1
            return i + 2 * j + qi + qj

        def potential_3mode(i, j, k, qi, qj, qk):
            calls["3"] += 1
            return i + 2 * j + 3 * k + qi + qj + qk

        nmode.nm.potential_2mode = potential_2mode
        nmode.nm.potential_3mode = potential_3mode
        nmode.get_heg = lambda ngridpts, optimized=False, ngridpts0=None: (
            [np.array([0.0, 0.5])] * 4,
            [np.eye(2)] * 4,
        )

        coeff = [np.eye(2) for _ in range(4)]
        ints2 = nmode.get_ints(2, ngridpts=2, onemode_coeff=coeff)
        ints3 = nmode.get_ints(3, ngridpts=2, onemode_coeff=coeff)

        self.assertEqual(calls["2"], 6 * 4)
        self.assertEqual(calls["3"], 4 * 8)
        self.assertEqual(ints2.shape, (6, self.mod._nmode_packed_size(2, 2)))
        self.assertEqual(ints3.shape, (4, self.mod._nmode_packed_size(3, 2)))
        t2_01 = self.mod._get_nmode_tensor_from_packed(ints2, 2, (0, 1), 2)
        t2_10 = self.mod._get_nmode_tensor_from_packed(ints2, 2, (1, 0), 2)
        np.testing.assert_allclose(t2_10, t2_01.transpose(1, 0, 3, 2))

    def test_save_and_read_dipoles_use_compact_per_mode_sym_storage(self):
        mol = self.make_molecule()
        mol.SaveDipoles()

        with h5py.File(self.ints_file, "r") as handle:
            self.assertEqual(handle["dip_ints"].attrs["storage"], "canonical_per_mode_sym_packed")
            self.assertEqual(sorted(handle["dip_ints/2/x"].keys()), ["1_2", "1_3", "1_4", "2_3", "2_4", "3_4"])
            self.assertEqual(sorted(handle["dip_ints/3/z"].keys()), ["1_2_3", "1_2_4", "1_3_4", "2_3_4"])
            self.assertEqual(handle["dip_ints/2/y/1_3"].shape, (36,))
            self.assertEqual(handle["dip_ints/3/z/1_2_4"].shape, (216,))

        read_mol = self.make_molecule()
        read_mol.dip_ints = [np.zeros((3, 0), dtype=float) for _ in range(5)]
        read_mol.ReadDipolesAsArrays()
        np.testing.assert_allclose(
            read_mol.get_dipole_tensor(2, 1, (2, 0)),
            self.raw_dips[(2, 1, (0, 2))].transpose(1, 0, 3, 2),
        )
        np.testing.assert_allclose(
            read_mol.get_dipole_tensor(3, 2, (3, 0, 1)),
            self.raw_dips[(3, 2, (0, 1, 3))].transpose(2, 0, 1, 5, 3, 4),
        )

        read_dense = self.make_molecule()
        read_dense.dip_ints = [np.zeros((3, 0), dtype=float) for _ in range(5)]
        read_dense.ReadDipoles()
        np.testing.assert_allclose(
            read_dense.dip_ints[1][1, 2, 0],
            self.raw_dips[(2, 1, (0, 2))].transpose(1, 0, 3, 2),
        )
        np.testing.assert_allclose(
            read_dense.dip_ints[2][2, 3, 0, 1],
            self.raw_dips[(3, 2, (0, 1, 3))].transpose(2, 0, 1, 5, 3, 4),
        )


if __name__ == "__main__":
    unittest.main()
