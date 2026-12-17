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
Offline tests (no network, no xmipp3) for the average_sub_unit protocol.

* TestAverageVolumeMath: the numerical code on synthetic arrays. The test
  volumes are linear functions of the voxel coordinates, for which trilinear
  interpolation is exact, so any error in the interpolation (axis order,
  weights, boundaries) shows up.
* TestAverageSubUnitSynthetic: the whole protocol on a synthetic map that
  contains three copies of the same subunit (with different amplitudes)
  placed at positions related by known rotations.
"""
import math
import os
import shutil
import tempfile
import unittest

import numpy as np
from Bio.PDB.Atom import Atom
from Bio.PDB.Chain import Chain
from Bio.PDB.Model import Model
from Bio.PDB.PDBIO import PDBIO
from Bio.PDB.Residue import Residue
from Bio.PDB.Structure import Structure

from pwem.emlib.image import ImageHandler
from pwem.protocols.protocol_import import ProtImportPdb
from pwem.protocols.protocol_import.volumes import ProtImportVolumes
from pyworkflow.tests import BaseTest, setupTestProject

from atomstructutils.protocols import ProtAverageSubunits


def rotationMatrix(axis, degrees):
    """3x3 right-handed rotation of 'degrees' around 'axis'"""
    axis = np.asarray(axis, dtype=float)
    axis /= np.linalg.norm(axis)
    a = math.radians(degrees)
    x, y, z = axis
    k = np.array([[0, -z, y], [z, 0, -x], [-y, x, 0]])
    return np.eye(3) + math.sin(a) * k + (1 - math.cos(a)) * (k @ k)


def homogeneous(rotation, translation):
    m = np.eye(4)
    m[:3, :3] = rotation
    m[:3, 3] = translation
    return m


class TestAverageVolumeMath(unittest.TestCase):
    """Numerical code of the protocol on synthetic arrays"""
    SHAPE = (30, 32, 34)  # (z, y, x)
    # linear function: v[z, y, x] = A*x + B*y + C*z + D
    A, B, C, D = 1., 10., 100., 5.

    @classmethod
    def linearVolume(cls):
        z, y, x = np.indices(cls.SHAPE).astype(float)
        return cls.A * x + cls.B * y + cls.C * z + cls.D

    @classmethod
    def linearAt(cls, x, y, z):
        return cls.A * x + cls.B * y + cls.C * z + cls.D

    def testAverageWithIdentity(self):
        """identity transformation: output == input inside the box and
        zero outside it"""
        data = self.linearVolume()
        out = ProtAverageSubunits.averageVolume(
            data, [np.eye(4)], lower=(5, 6, 7), upper=(20, 22, 24))
        self.assertEqual(out.shape, data.shape)
        np.testing.assert_allclose(out[7:25, 6:23, 5:21],
                                   data[7:25, 6:23, 5:21], atol=1e-9)
        outside = np.ones(data.shape, bool)
        outside[7:25, 6:23, 5:21] = False
        self.assertEqual(np.abs(out[outside]).max(), 0.)

    def _checkAgainstLinear(self, matrix, lower, upper):
        data = self.linearVolume()
        out = ProtAverageSubunits.averageVolume(
            data, [matrix], lower=lower, upper=upper)
        x0, y0, z0 = lower
        x1, y1, z1 = upper
        z, y, x = np.mgrid[z0:z1 + 1, y0:y1 + 1, x0:x1 + 1].astype(float)
        moved = matrix[:3, :3] @ np.array([x.ravel(), y.ravel(), z.ravel()])
        moved += matrix[:3, 3:4]
        expected = (self.linearAt(x, y, z).ravel() +
                    self.linearAt(*moved)) / 2.
        np.testing.assert_allclose(
            out[z0:z1 + 1, y0:y1 + 1, x0:x1 + 1].ravel(), expected,
            atol=1e-6)

    def testAverageWithFractionalShift(self):
        """different fractional part in x, y and z: this fails if the
        interpolation weights of two axes are exchanged"""
        matrix = homogeneous(np.eye(3), (2.3, 1.6, 3.7))
        self._checkAgainstLinear(matrix, lower=(5, 6, 7), upper=(20, 22, 20))

    def testAverageWithRotation(self):
        # rotate around the center of the volume
        center = np.array([17., 16., 15.])
        rot = rotationMatrix((1, 2, 3), 25.)
        matrix = homogeneous(rot, center - rot @ center + (0.4, -0.7, 0.9))
        self._checkAgainstLinear(matrix, lower=(12, 12, 11), upper=(22, 20, 19))

    def testAverageSeveralMatrices(self):
        data = self.linearVolume()
        m1 = homogeneous(np.eye(3), (2.5, 0., 0.))
        m2 = homogeneous(np.eye(3), (0., 1.5, 3.25))
        out = ProtAverageSubunits.averageVolume(
            data, [m1, m2], lower=(8, 8, 8), upper=(20, 20, 20))
        expected = (self.linearAt(14., 14., 14.) +
                    self.linearAt(16.5, 14., 14.) +
                    self.linearAt(14., 15.5, 17.25)) / 3.
        self.assertAlmostEqual(out[14, 14, 14], expected, places=6)

    def testBoundingBoxInsideVolume(self):
        # sampling 2 A, origin of the map (voxel 0) at (-10, -20, -30) A
        origin = np.array([-10., -20., -30., 1.])
        boxA = np.ones((2, 4))
        boxA[0, :3] = (0., 0., 0.)
        boxA[1, :3] = (20., 10.5, 7.)
        lower, upper, clipped = ProtAverageSubunits.boundingBoxToVoxels(
            boxA, 2., origin, (30, 32, 34))
        self.assertEqual(tuple(lower), (5, 10, 15))   # floor((p - o) / s)
        self.assertEqual(tuple(upper), (15, 16, 19))  # ceil((p - o) / s)
        self.assertFalse(clipped)

    def testBoundingBoxIsClipped(self):
        """a box that sticks out of the volume must be clipped, not
        raise IndexError nor wrap around"""
        origin = np.array([0., 0., 0., 1.])
        boxA = np.ones((2, 4))
        boxA[0, :3] = (-5., 3., 2.)
        boxA[1, :3] = (100., 10., 9.)
        shape = (30, 32, 34)  # z, y, x
        lower, upper, clipped = ProtAverageSubunits.boundingBoxToVoxels(
            boxA, 1., origin, shape)
        self.assertTrue(clipped)
        self.assertEqual(tuple(lower), (0, 3, 2))
        self.assertEqual(tuple(upper), (33, 10, 9))
        # and the average must run
        data = self.linearVolume()
        out = ProtAverageSubunits.averageVolume(data, [np.eye(4)],
                                                lower, upper)
        self.assertEqual(out.shape, data.shape)

    def testBoundingBoxOutsideVolume(self):
        origin = np.array([0., 0., 0., 1.])
        boxA = np.ones((2, 4))
        boxA[0, :3] = (500., 500., 500.)
        boxA[1, :3] = (510., 510., 510.)
        with self.assertRaises(ValueError):
            ProtAverageSubunits.boundingBoxToVoxels(
                boxA, 1., origin, (30, 32, 34))


# ---------------------------------------------------------------------------
# whole protocol on a synthetic map
# ---------------------------------------------------------------------------
DIM = 64
SAMPLING = 1.  # A
SIGMA = 2.  # A, size of each atom density
# atoms (CA) of the reference subunit, relative to its center (A)
OFFSETS = np.array([[0., 0., 0.], [4., 1., -2.], [-3., 3., 2.],
                    [2., -4., 3.], [-2., -3., -4.], [3., 4., 4.]])
HEIGHTS = np.array([1., 2., 3., 1.5, 2.5, 1.])  # density of each atom
# center of the reference subunit (A). It is perpendicular to the rotation
# axis (1, 2, 3) so the three subunits are far from each other (27 A) and
# the density of one subunit does not reach the box of the others.
CENTER = np.array([15., 0., -5.])
# the other subunits are the reference one rotated by these matrices
ROTATIONS = [np.eye(3),
             rotationMatrix((1, 2, 3), 120.),
             rotationMatrix((1, 2, 3), 240.)]
AMPLITUDES = [1., 2., 3.]  # relative density of each subunit


class TestAverageSubUnitSynthetic(BaseTest):

    @classmethod
    def setUpClass(cls):
        setupTestProject(cls)
        cls.tmpDir = tempfile.mkdtemp(prefix='avg_subunits_test_')
        cls.coords = [(rot @ (CENTER + OFFSETS).T).T for rot in ROTATIONS]
        cls.pdbs = [cls._importPdb(cls._writePdb(i, c))
                    for i, c in enumerate(cls.coords)]
        cls.volume = cls._importVolume()

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmpDir, ignore_errors=True)

    @classmethod
    def _writePdb(cls, index, coords):
        structure = Structure('s%d' % index)
        model = Model(0)
        structure.add(model)
        chain = Chain('A')
        model.add(chain)
        for i, xyz in enumerate(coords, 1):
            residue = Residue((' ', i, ' '), 'ALA', '    ')
            chain.add(residue)
            residue.add(Atom('CA', np.round(xyz, 3), 0., 1., ' ', ' CA ',
                             i, 'C'))
        fileName = os.path.join(cls.tmpDir, 'subunit%d.pdb' % index)
        io = PDBIO()
        io.set_structure(structure)
        io.save(fileName)
        return fileName

    @classmethod
    def _importPdb(cls, fileName):
        args = {'inputPdbData': ProtImportPdb.IMPORT_FROM_FILES,
                'pdbId': fileName,
                'pdbFile': fileName,
                # just copy the file: no conversion with ChimeraX
                'skipChimera': True}
        prot = cls.newProtocol(ProtImportPdb, **args)
        prot.setObjLabel('import %s' % os.path.basename(fileName))
        cls.launchProtocol(prot)
        return prot.outputPdb

    @classmethod
    def _importVolume(cls):
        """import a map with a gaussian at each atom of each subunit. The
        density is placed using the shifts from origin that Scipion
        assigns to the imported map"""
        fileName = os.path.join(cls.tmpDir, 'map.mrc')
        # first import an empty map just to know the origin
        cls.writeMap(fileName, np.zeros((DIM, DIM, DIM), np.float32))
        shifts = cls._importMap(fileName).getShiftsFromOrigin()
        cls.shifts = np.array(shifts, dtype=float)
        data = np.zeros((DIM, DIM, DIM))
        z, y, x = np.indices((DIM, DIM, DIM)).astype(float)
        pos = np.stack([x, y, z], axis=-1) * SAMPLING + cls.shifts
        for coords, amplitude in zip(cls.coords, AMPLITUDES):
            for xyz, height in zip(coords, HEIGHTS):
                d2 = ((pos - xyz) ** 2).sum(axis=-1)
                data += amplitude * height * np.exp(-d2 / (2 * SIGMA ** 2))
        cls.density = data
        cls.writeMap(fileName, data.astype(np.float32))
        return cls._importMap(fileName)

    @staticmethod
    def writeMap(fileName, data):
        img = ImageHandler().createImage()
        img.setData(data)
        img.write(fileName)

    @classmethod
    def _importMap(cls, fileName):
        args = {'importFrom': ProtImportVolumes.IMPORT_FROM_FILES,
                'filesPath': os.path.dirname(fileName),
                'filesPattern': os.path.basename(fileName),
                'samplingRate': SAMPLING}
        prot = cls.newProtocol(ProtImportVolumes, **args)
        prot.setObjLabel('import synthetic map')
        cls.launchProtocol(prot)
        return prot.outputVolume

    def _run(self, **kwargs):
        args = {'inputVolume': self.volume,
                'atomStructReference': self.pdbs[0],
                'otherAtomStructs': self.pdbs[1:],
                'rangeStart': -1,
                'rangeEnd': -1,
                'expand': 3.}
        args.update(kwargs)
        prot = self.newProtocol(ProtAverageSubunits, **args)
        prot.setObjLabel('average synthetic subunits')
        self.launchProtocol(prot)
        return prot

    def _readMap(self, fileName):
        img = ImageHandler().createImage()
        img.read(fileName)
        return img.getData()

    def testAverage(self):
        prot = self._run()
        out = self._readMap(prot.outVol.getFileName())
        self.assertEqual(out.shape, self.density.shape)

        # box of the reference subunit in voxels (CA positions +- expand)
        ref = self.coords[0]
        lower = np.floor((ref.min(axis=0) - 3. - self.shifts) / SAMPLING)
        upper = np.ceil((ref.max(axis=0) + 3. - self.shifts) / SAMPLING)
        lower = lower.astype(int) + 1  # stay away from the border of the box
        upper = upper.astype(int) - 1
        box = (slice(lower[2], upper[2] + 1),
               slice(lower[1], upper[1] + 1),
               slice(lower[0], upper[0] + 1))

        # The three subunits have amplitudes 1, 2 and 3: the average inside
        # the box must be (1 + 2 + 3) / 3 = 2 times the reference subunit.
        # Only the reference subunit contributes to the input inside the box
        # (the others are far away) so: expected = mean(AMPLITUDES) * input
        # restricted to the reference subunit.
        refOnly = self._densityOf(0)
        # check the test scene: the other subunits do not reach the box
        others = self._densityOf(1) + self._densityOf(2)
        self.assertLess(others[box].max(), 1e-3 * refOnly[box].max())
        expected = np.mean(AMPLITUDES) / AMPLITUDES[0] * refOnly
        peak = expected[box].max()
        error = np.abs(out[box] - expected[box]).max()
        # Linear interpolation of a gaussian of sigma = 2 voxels has an error
        # of up to ~9 % of the peak (the interpolation code itself is
        # tested exactly in TestAverageVolumeMath). A wrong transformation
        # or interpolation gives errors of 40 % or more.
        self.assertLess(error, 0.10 * peak,
                        "averaged map differs from the expected one: "
                        "max error %f, peak %f" % (error, peak))
        # the subunits other than the reference are not copied to the output
        center = np.round((self.coords[1].mean(axis=0) -
                           self.shifts) / SAMPLING).astype(int)
        self.assertEqual(out[center[2], center[1], center[0]], 0.)

    def _densityOf(self, index):
        """density of subunit 'index' only, with amplitude 1 * AMPLITUDES"""
        z, y, x = np.indices((DIM, DIM, DIM)).astype(float)
        pos = np.stack([x, y, z], axis=-1) * SAMPLING + self.shifts
        data = np.zeros((DIM, DIM, DIM))
        for xyz, height in zip(self.coords[index], HEIGHTS):
            d2 = ((pos - xyz) ** 2).sum(axis=-1)
            data += AMPLITUDES[index] * height * np.exp(-d2 / (2 * SIGMA ** 2))
        return data

    def testRmsIsReportedAndSmall(self):
        prot = self._run()
        summary = "\n".join(prot._summary())
        # atoms are exactly related by rotations (rounded to 0.001 A)
        self.assertIn("rms", summary.lower())
        rms = [float(w) for w in summary.replace(",", " ").split()
               if w.replace(".", "", 1).isdigit()]
        self.assertTrue(len(rms) >= 2, summary)
        self.assertLess(max(rms), 0.01)

    def testSummaryAfterReload(self):
        """the summary must not depend on in-memory state"""
        prot = self._run()
        reloaded = self.proj.getProtocol(prot.getObjId())
        self.assertEqual(reloaded._summary(), prot._summary())

    def testValidateNoOtherStructures(self):
        args = {'inputVolume': self.volume,
                'atomStructReference': self.pdbs[0]}
        prot = self.newProtocol(ProtAverageSubunits, **args)
        errors = prot._validate()
        self.assertTrue(errors, "empty list of structures not detected")

    def testValidateRange(self):
        args = {'inputVolume': self.volume,
                'atomStructReference': self.pdbs[0],
                'otherAtomStructs': self.pdbs[1:],
                'rangeStart': 5, 'rangeEnd': 2}
        prot = self.newProtocol(ProtAverageSubunits, **args)
        self.assertTrue(prot._validate(), "start > end not detected")


if __name__ == '__main__':
    unittest.main()
