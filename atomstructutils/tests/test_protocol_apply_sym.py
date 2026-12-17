# ***************************************************************************
# * Authors:    Roberto Marabini (roberto@cnb.csic.es)
# *
# * This program is free software; you can redistribute it and/or modify
# * it under the terms of the GNU Affero General Public License as published
# * by the Free Software Foundation; either version 3 of the License, or
# * (at your option) any later version.
# *
# * This program is distributed in the hope that it will be useful,
# * but WITHOUT ANY WARRANTY; without even the implied warranty of
# * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# * GNU Affero General Public License for more details.
# *
# *  All comments concerning this program package may be sent to the
# *  e-mail address 'scipion@cnb.csic.es'
# ***************************************************************************/

"""
Tests for the apply_sym protocol (ProtAtomStructApplySymmetry).

A structure with a single atom, placed at a generic position (not on any
symmetry axis), is symmetrized with every symmetry group offered by the
protocol. The positions of the atoms of the output structure (the orbit of
the point) are then compared with what is expected from the group:
  * the number of copies is the order of the group,
  * all copies are different, are at the same distance from the origin and
    have different chain ids,
  * the symmetry operations that define the group (n-fold and 2-fold axes)
    map the original atom onto one of the copies.
"""
import math
import os
import shutil
import tempfile

import numpy as np
from Bio.PDB.Atom import Atom
from Bio.PDB.Chain import Chain
from Bio.PDB.Model import Model
from Bio.PDB.Residue import Residue
from Bio.PDB.Structure import Structure
from Bio.PDB.mmcifio import MMCIFIO

from pwem.constants import (SYM_CYCLIC, SYM_DIHEDRAL_X, SYM_DIHEDRAL_Y,
                            SYM_TETRAHEDRAL, SYM_TETRAHEDRAL_Z3,
                            SYM_TETRAHEDRAL_Z3R, SYM_OCTAHEDRAL,
                            SYM_HELICAL, SYM_I222, SYM_I222r, SYM_In25,
                            SYM_In25r, SYM_I2n3, SYM_I2n3r, SYM_I2n5,
                            SYM_I2n5r)
from pwem.convert.atom_struct import AtomicStructHandler
from pwem.protocols.protocol_import import ProtImportPdb
from pyworkflow.tests import BaseTest, setupTestProject

from atomstructutils.protocols import ProtAtomStructApplySymmetry
from atomstructutils.protocols.protocol_apply_sym import SUPPORTED_SYMMETRIES

# point that does not lie on any symmetry axis (Angstroms)
POINT = np.array([10., 3., 7.])
TOLERANCE = 1e-2  # coordinates are written with 3 decimals in the cif file


def rotation(axis, degrees):
    """3x3 matrix, right-handed rotation of 'degrees' around 'axis'"""
    axis = np.asarray(axis, dtype=float)
    axis /= np.linalg.norm(axis)
    a = math.radians(degrees)
    x, y, z = axis
    k = np.array([[0, -z, y], [z, 0, -x], [-y, x, 0]])
    return np.eye(3) + math.sin(a) * k + (1 - math.cos(a)) * (k @ k)


X, Y, Z = (1, 0, 0), (0, 1, 0), (0, 0, 1)


class TestApplySymmetry(BaseTest):

    @classmethod
    def setUpClass(cls):
        setupTestProject(cls)
        cls.tmpDir = tempfile.mkdtemp(prefix='apply_sym_test_')
        cls.cifFileName = cls._createCifFile(
            os.path.join(cls.tmpDir, 'one_atom.cif'))
        cls.pdb = cls._importStructure(cls.cifFileName)

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmpDir, ignore_errors=True)

    # ------------------------------------------------------------ helpers
    @classmethod
    def _createCifFile(cls, fileName):
        """create a cif file with a single atom at POINT"""
        structure = Structure('test')
        model = Model(0)
        structure.add(model)
        chain = Chain('A')
        model.add(chain)
        residue = Residue((' ', 1, ' '), 'ALA', '    ')
        chain.add(residue)
        residue.add(Atom('CA', POINT, 0., 1., ' ', ' CA ', 1, 'C'))
        io = MMCIFIO()
        io.set_structure(structure)
        io.save(fileName)
        return fileName

    @classmethod
    def _importStructure(cls, fileName):
        args = {'inputPdbData': ProtImportPdb.IMPORT_FROM_FILES,
                'pdbId': fileName,
                'pdbFile': fileName,
                # just copy the file: no conversion with ChimeraX
                'skipChimera': True}
        prot = cls.newProtocol(ProtImportPdb, **args)
        prot.setObjLabel('import one atom structure')
        cls.launchProtocol(prot)
        return prot.outputPdb

    def _applySymmetry(self, sym, **kwargs):
        """run the protocol and return (coordinates (N,3), chain ids)"""
        args = {'pdbFileToBeRefined': self.pdb,
                'symmetryGroup': SUPPORTED_SYMMETRIES.index(sym)}
        args.update(kwargs)
        prot = self.newProtocol(ProtAtomStructApplySymmetry, **args)
        prot.setObjLabel('apply sym %d' % sym)
        self.launchProtocol(prot)
        output = prot.symmetrizedAtomStruct
        self.assertIsNotNone(output, "protocol did not create an output")
        structure = AtomicStructHandler(output.getFileName()).getStructure()
        coords = np.array([atom.coord for atom in structure.get_atoms()])
        chains = [chain.id for chain in structure.get_chains()]
        return coords, chains

    def _checkOrbit(self, coords, chains, expectedCopies):
        """checks that do not depend on the symmetry group"""
        self.assertEqual(len(coords), expectedCopies,
                         "wrong number of copies")
        self.assertEqual(len(set(chains)), expectedCopies,
                         "chain ids are not unique: %s" % chains)
        # no coincident copies (in particular, no repeated identity)
        for i in range(len(coords)):
            for j in range(i + 1, len(coords)):
                self.assertGreater(np.linalg.norm(coords[i] - coords[j]),
                                   TOLERANCE,
                                   "copies %d and %d coincide" % (i, j))

    def _checkSphere(self, coords):
        """pure rotations keep the distance to the origin"""
        radii = np.linalg.norm(coords, axis=1)
        self.assertTrue(np.allclose(radii, np.linalg.norm(POINT),
                                    atol=TOLERANCE))

    def _assertHasImage(self, coords, expected, msg=''):
        """the point 'expected' must be one of the atoms in coords"""
        distance = np.linalg.norm(coords - expected, axis=1).min()
        self.assertLess(distance, TOLERANCE,
                        "%s: %s is not in the output" % (msg, expected))

    def _assertHasRotation(self, coords, axis, degrees):
        self._assertHasImage(coords, rotation(axis, degrees) @ POINT,
                             "rotation %s deg around %s" % (degrees, axis))

    def _checkNFold(self, coords, axis, n):
        for k in range(n):
            self._assertHasRotation(coords, axis, k * 360. / n)

    def _checkGroupClosed(self, coords):
        """the orbit of a point must be mapped onto itself by every
        rotation that maps POINT onto one of the copies"""
        # rotation that sends POINT to each copy is not unique in general
        # (any rotation around POINT). A closure test on the points
        # themselves is not possible: check instead that the set of
        # pairwise distances seen from every copy is the same.
        reference = None
        for p in coords:
            dists = np.sort(np.linalg.norm(coords - p, axis=1))
            if reference is None:
                reference = dists
            self.assertTrue(np.allclose(dists, reference, atol=TOLERANCE),
                            "the copies do not form a symmetric orbit")

    # -------------------------------------------------------------- tests
    def testCyclic(self):
        n = 5
        coords, chains = self._applySymmetry(SYM_CYCLIC, symmetryOrder=n)
        self._checkOrbit(coords, chains, n)
        self._checkSphere(coords)
        self._checkNFold(coords, Z, n)
        # z does not change in a cyclic symmetry
        self.assertTrue(np.allclose(coords[:, 2], POINT[2], atol=TOLERANCE))

    def testCyclicC1(self):
        """C1 is the identity: a single copy equal to the input"""
        coords, chains = self._applySymmetry(SYM_CYCLIC, symmetryOrder=1)
        self._checkOrbit(coords, chains, 1)
        self.assertTrue(np.allclose(coords[0], POINT, atol=TOLERANCE))

    def testDihedralX(self):
        n = 3
        coords, chains = self._applySymmetry(SYM_DIHEDRAL_X,
                                             symmetryOrder=n)
        self._checkOrbit(coords, chains, 2 * n)
        self._checkSphere(coords)
        self._checkNFold(coords, Z, n)
        self._assertHasRotation(coords, X, 180)  # 2-fold along x
        self._checkGroupClosed(coords)

    def testDihedralY(self):
        n = 4
        coords, chains = self._applySymmetry(SYM_DIHEDRAL_Y,
                                             symmetryOrder=n)
        self._checkOrbit(coords, chains, 2 * n)
        self._checkSphere(coords)
        self._checkNFold(coords, Z, n)
        self._assertHasRotation(coords, Y, 180)  # 2-fold along y
        self._checkGroupClosed(coords)

    def _checkTetrahedral(self, sym):
        coords, chains = self._applySymmetry(sym)
        self._checkOrbit(coords, chains, 12)
        self._checkSphere(coords)
        self._checkGroupClosed(coords)
        return coords

    def testTetrahedral222(self):
        coords = self._checkTetrahedral(SYM_TETRAHEDRAL)
        # 2-fold along x, y and z
        for axis in (X, Y, Z):
            self._assertHasRotation(coords, axis, 180)

    def testTetrahedralZ3(self):
        coords = self._checkTetrahedral(SYM_TETRAHEDRAL_Z3)
        self._checkNFold(coords, Z, 3)  # 3-fold along z

    def testTetrahedralZ3r(self):
        coords = self._checkTetrahedral(SYM_TETRAHEDRAL_Z3R)
        self._checkNFold(coords, Z, 3)  # 3-fold along z

    def testOctahedral(self):
        coords, chains = self._applySymmetry(SYM_OCTAHEDRAL)
        self._checkOrbit(coords, chains, 24)
        self._checkSphere(coords)
        self._checkGroupClosed(coords)
        # 4-fold along x, y and z
        for axis in (X, Y, Z):
            self._checkNFold(coords, axis, 4)
        # 3-fold along the cube diagonal
        self._checkNFold(coords, (1, 1, 1), 3)

    def _checkIcosahedral(self, sym):
        coords, chains = self._applySymmetry(sym)
        self._checkOrbit(coords, chains, 60)
        self._checkSphere(coords)
        self._checkGroupClosed(coords)
        return coords

    def testIcosahedral222(self):
        coords = self._checkIcosahedral(SYM_I222)
        for axis in (X, Y, Z):  # 2-fold along x, y and z
            self._assertHasRotation(coords, axis, 180)

    def testIcosahedral222r(self):
        coords = self._checkIcosahedral(SYM_I222r)
        for axis in (X, Y, Z):  # 222 rotated 90 degrees around z
            self._assertHasRotation(coords, axis, 180)

    def testIcosahedralN25(self):
        coords = self._checkIcosahedral(SYM_In25)
        self._assertHasRotation(coords, Y, 180)  # 2-fold along y
        self._checkNFold(coords, Z, 5)  # 5-fold along z

    def testIcosahedralN25r(self):
        coords = self._checkIcosahedral(SYM_In25r)
        self._assertHasRotation(coords, Y, 180)
        self._checkNFold(coords, Z, 5)

    def testIcosahedral2N3(self):
        coords = self._checkIcosahedral(SYM_I2n3)
        self._assertHasRotation(coords, X, 180)  # 2-fold along x
        self._checkNFold(coords, Z, 3)  # 3-fold along z

    def testIcosahedral2N3r(self):
        coords = self._checkIcosahedral(SYM_I2n3r)
        self._assertHasRotation(coords, X, 180)
        self._checkNFold(coords, Z, 3)

    def testIcosahedral2N5(self):
        coords = self._checkIcosahedral(SYM_I2n5)
        self._assertHasRotation(coords, X, 180)  # 2-fold along x
        self._checkNFold(coords, Z, 5)  # 5-fold along z

    def testIcosahedral2N5r(self):
        coords = self._checkIcosahedral(SYM_I2n5r)
        self._assertHasRotation(coords, X, 180)
        self._checkNFold(coords, Z, 5)

    def testHelical(self):
        rise, twist, repeats = 5., 30., 2
        coords, chains = self._applySymmetry(SYM_HELICAL,
                                             helicalRise=rise,
                                             helicalAngle=twist,
                                             helicalRepeats=repeats)
        self._checkOrbit(coords, chains, 2 * repeats + 1)
        for k in range(-repeats, repeats + 1):
            expected = rotation(Z, k * twist) @ POINT + np.array(
                [0., 0., k * rise])
            self._assertHasImage(coords, expected, "helical copy %d" % k)

    def _validate(self, **kwargs):
        args = {'pdbFileToBeRefined': self.pdb,
                'symmetryGroup': SUPPORTED_SYMMETRIES.index(SYM_CYCLIC)}
        args.update(kwargs)
        prot = self.newProtocol(ProtAtomStructApplySymmetry, **args)
        return prot._validate()

    def testValidate(self):
        self.assertEqual(self._validate(symmetryOrder=3), [])
        self.assertTrue(self._validate(pdbFileToBeRefined=None),
                        "null input not detected")
        self.assertTrue(self._validate(symmetryOrder=0),
                        "order 0 not detected")
        helical = SUPPORTED_SYMMETRIES.index(SYM_HELICAL)
        self.assertTrue(self._validate(symmetryGroup=helical,
                                       helicalRepeats=-1),
                        "negative helical repeats not detected")
        self.assertTrue(self._validate(symmetryGroup=helical,
                                       helicalRepeats=2, helicalRise=0.,
                                       helicalAngle=0.),
                        "helical rise = twist = 0 not detected")
        self.assertEqual(self._validate(symmetryGroup=helical,
                                        helicalRepeats=2, helicalRise=5.,
                                        helicalAngle=0.), [])

    def testSummary(self):
        prot = self.newProtocol(ProtAtomStructApplySymmetry,
                                pdbFileToBeRefined=self.pdb,
                                symmetryGroup=SUPPORTED_SYMMETRIES.index(
                                    SYM_CYCLIC),
                                symmetryOrder=4)
        self.launchProtocol(prot)
        self.assertIn("4 copies", " ".join(prot._summary()))

    def testAllSymmetriesAreTested(self):
        """fail if a symmetry is added to the protocol without a test"""
        tested = {SYM_CYCLIC, SYM_DIHEDRAL_X, SYM_DIHEDRAL_Y,
                  SYM_TETRAHEDRAL, SYM_TETRAHEDRAL_Z3, SYM_TETRAHEDRAL_Z3R,
                  SYM_OCTAHEDRAL, SYM_HELICAL, SYM_I222, SYM_I222r,
                  SYM_In25, SYM_In25r, SYM_I2n3, SYM_I2n3r, SYM_I2n5,
                  SYM_I2n5r}
        self.assertEqual(set(SUPPORTED_SYMMETRIES), tested)
