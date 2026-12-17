# **************************************************************************
# *
# * Authors:     Marta Martinez (mmmtnez@cnb.csic.es)
# *              Roberto Marabini (roberto@cnb.csic.es)
# *
# * Unidad de  Bioinformatica of Centro Nacional de Biotecnologia , CSIC
# *
# * This program is free software; you can redistribute it and/or modify
# * it under the terms of the GNU General Public License as published by
# * the Free Software Foundation; either version 2 of the License, or
# * (at your option) any later version.
# *
# * This program is distributed in the hope that it will be useful,
# * but WITHOUT ANY WARRANTY; without even the implied warranty of
# * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# * GNU General Public License for more details.
# *
# * You should have received a copy of the GNU General Public License
# * along with this program; if not, write to the Free Software
# * Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA
# * 02111-1307  USA
# *
# *  All comments concerning this program package may be sent to the
# *  e-mail address 'scipion@cnb.csic.es'
# *
# **************************************************************************
import json
import os

import numpy as np
from scipy.ndimage import map_coordinates

from pwem.convert import Ccp4Header
from pwem.convert.atom_struct import AtomicStructHandler
from pwem.emlib.image import ImageHandler
from pwem.objects import Volume
from pwem.protocols import EMProtocol
from pwem.viewers import Chimera
from pyworkflow.protocol.params import (IntParam,
                                        MultiPointerParam,
                                        PointerParam, FloatParam)


class ProtAverageSubunits(EMProtocol):
    """Average the density of subunits of a map that are related by the
    given atomic structures. For example hexons in a unit cell.
    The alpha carbons of the atomic structures are used to compute the
    transformation between the reference subunit and each other subunit.
    The output map is the average inside the bounding box of the reference
    atomic structure and zero outside it."""
    _label = 'average_sub_unit'
    _program = ""
    INFO_FILE = "average_info.json"

    def outputFileName(self):
        return self._getExtraPath("outPut.mrc")

    def infoFileName(self):
        return self._getExtraPath(self.INFO_FILE)

    # --------------------------- DEFINE param functions -------------------
    def _defineParams(self, form):
        form.addSection(label='Input')
        form.addParam('inputVolume', PointerParam, pointerClass="Volume",
                      label='Input Volume', allowsNull=True,
                      important=True,
                      help="Volume to process")
        form.addParam('atomStructReference', PointerParam,
                      pointerClass="AtomStruct",
                      label='Reference atomic structure', allowsNull=True,
                      important=True,
                      help="Input the reference atomic structure.")
        form.addParam('otherAtomStructs', MultiPointerParam,
                      pointerClass="AtomStruct", allowsNull=True,
                      label='Other atomic structures',
                      help="Atomic structures of the other subunits. They "
                           "must have the same number of chains as the "
                           "reference.")
        form.addParam('rangeStart', IntParam,
                      label="First Residue", allowsNull=True,
                      default=-1,
                      help="First residue to be taken into account"
                           " -1 -> first residue")
        form.addParam('rangeEnd', IntParam,
                      label="Last Residue", allowsNull=True,
                      default=-1,
                      help="Last residue to be taken into account"
                           " -1 -> last residue")
        form.addParam('expand', FloatParam,
                      label="Bounding box margin (A)", allowsNull=True,
                      default=3,
                      help="The region that is averaged is the bounding "
                           "box of the alpha carbons of the reference "
                           "atomic structure enlarged by this number of "
                           "Angstroms.")

    # --------------------------- INSERT steps functions -------------------
    def _insertAllSteps(self):
        self._insertFunctionStep('averageStep')
        self._insertFunctionStep('createOutputStep')

    # --------------------------- STEPS functions --------------------------
    def averageStep(self):
        """Average the pixel values of the pixels related by symmetry"""
        # 1) get sampling and origin
        volume = self.inputVolume.get()
        origin = np.ones(4)
        origin[:3] = volume.getShiftsFromOrigin()
        sampling = volume.getSamplingRate()

        # 2) matrices that relate the other atomic structures with the
        # reference one, in the voxel system of coordinates
        refHandler = AtomicStructHandler(
            self.atomStructReference.get().getFileName())
        matrices, rmsList, names = self.computeTransformationMatrices(
            refHandler, origin, sampling)

        # 3) voxel values. Index order is (z, y, x)
        ih = ImageHandler()
        img = ih.createImage()
        img.read(volume.getLocation())
        data = img.getData()

        # 4) bounding box of the reference atomic structure (A) -> voxels
        boundingBoxA = np.ones((2, 4))
        boundingBoxA[:, :3] = refHandler.getBoundingBox(
            expand=self.expand.get())
        lower, upper, clipped = self.boundingBoxToVoxels(
            boundingBoxA, sampling, origin, data.shape)
        if clipped:
            self.warning("The bounding box of the reference atomic "
                         "structure is partially outside the volume. "
                         "It has been clipped.")

        # 5) average
        outData = self.averageVolume(data, matrices, lower, upper)
        img.setData(outData.astype(data.dtype))
        outFn = self.outputFileName()
        img.write(outFn)
        shifts = volume.getOrigin(force=True).getShifts()
        Ccp4Header.fixFile(outFn, outFn, shifts, sampling,
                           Ccp4Header.START)

        # 6) save what is needed by the summary and the viewer
        info = {'names': names,
                'rms': rmsList,
                'boundingBoxA': boundingBoxA[:, :3].tolist(),
                'boundingBoxVoxels': [list(map(int, lower)),
                                      list(map(int, upper))],
                'clipped': bool(clipped)}
        with open(self.infoFileName(), 'w') as f:
            json.dump(info, f)

    def createOutputStep(self):
        inVol = self.inputVolume.get()
        outVol = Volume()
        outVol.setSamplingRate(inVol.getSamplingRate())
        outVol.setOrigin(inVol.getOrigin(force=True))
        outVol.setFileName(self.outputFileName())
        self._defineOutputs(outVol=outVol)
        self._defineSourceRelation(self.inputVolume, outVol)
        self._writeChimeraScript(inVol, outVol)

    # --------------------------- UTILS functions --------------------------
    def getInfo(self):
        """information saved by averageStep, None if not available"""
        fileName = self.infoFileName()
        if not os.path.exists(fileName):
            return None
        with open(fileName) as f:
            return json.load(f)

    def computeTransformationMatrices(self, refHandler, origin, sampling):
        """ compute transformation matrix between the reference
        atom structure (self.atomStructReference) and the other
        atom structures (self.otherAtomStructs)
        The matrices are computed from the alpha carbons of the residues
        that are present in both structures, transformed to the
        voxel system of coordinates and inverted: they move a point of
        the reference subunit to the equivalent point in the other subunit.

        :param refHandler: AtomicStructHandler of the reference structure
        :param origin: origin of the map, 4 elements (A)
        :param sampling: sampling rate of the map (A/pixel)
        :return: list of matrices (4x4), list of rms (A), list of names
        """
        matrices = []
        rmsList = []
        names = []
        atomToVoxel = self.convertAtomicModel2UnitCellMatrix(sampling, origin)
        voxelToAtom = np.linalg.inv(atomToVoxel)

        for aStruct in self.otherAtomStructs:
            atomStructFn = aStruct.get().getFileName()
            try:
                # matrix that moves atomStructFn to the reference (A)
                matrix, rms = refHandler.getTransformMatrix(
                    atomStructFn, self.rangeStart.get(), self.rangeEnd.get())
            except KeyError as e:
                raise Exception(
                    "Residue without alpha carbon (CA) found while "
                    "comparing %s with the reference atomic structure: "
                    "%s. Only structures with protein chains are "
                    "supported." % (atomStructFn, e))
            # the same transformation, in voxels
            matrixUnitCell = atomToVoxel @ matrix @ voxelToAtom
            # we need the opposite one: to sample the other subunit at the
            # place equivalent to each voxel of the reference subunit
            matrices.append(np.linalg.inv(matrixUnitCell))
            rmsList.append(float(rms))
            names.append(os.path.basename(atomStructFn))
        return matrices, rmsList, names

    @staticmethod
    def convertAtomicModel2UnitCellMatrix(sampling, origin):
        """ Compute matrix that transform points in atomic structs (A)
            to unit cell (px) system. p' = (p - origin ) /sampling"""
        shiftScale = np.eye(4, dtype=float)
        shiftScale[:3, :3] /= sampling
        shiftScale[:3, 3] = -np.asarray(origin)[:3] / sampling
        return shiftScale

    @staticmethod
    def boundingBoxToVoxels(boundingBoxA, sampling, origin, shape):
        """Convert a bounding box in Angstroms to voxel indexes.

        :param boundingBoxA: (2, 3 or 4) array, opposite corners (A)
        :param sampling: A/pixel
        :param origin: coordinates (A) of voxel (0, 0, 0)
        :param shape: shape of the volume, (z, y, x)
        :return: lower and upper corner (x, y, z) in voxels, both included,
                 clipped to the volume, and a flag that is True if the box
                 had to be clipped.
        :raise ValueError: if the box does not overlap with the volume
        """
        corners = (np.asarray(boundingBoxA, dtype=float)[:, :3] -
                   np.asarray(origin, dtype=float)[:3]) / sampling
        lower = np.floor(corners.min(axis=0)).astype(int)
        upper = np.ceil(corners.max(axis=0)).astype(int)
        last = np.array([shape[2], shape[1], shape[0]]) - 1  # x, y, z
        clippedLower = np.maximum(lower, 0)
        clippedUpper = np.minimum(upper, last)
        if np.any(clippedLower > clippedUpper):
            raise ValueError("The bounding box of the reference atomic "
                             "structure is outside the volume. Check that "
                             "the atomic structure and the map are in the "
                             "same system of coordinates.")
        clipped = bool(np.any(clippedLower != lower) or
                       np.any(clippedUpper != upper))
        return clippedLower, clippedUpper, clipped

    @staticmethod
    def averageVolume(data, matrices, lower, upper):
        """Average the density of the box with the density of the regions
        related to it by 'matrices'.

        :param data: 3D array, index order (z, y, x)
        :param matrices: list of 4x4 matrices in voxels. Each one moves a
                         point (x, y, z) of the box to the equivalent point
                         that is averaged with it.
        :param lower: (x, y, z) first voxel of the box (included)
        :param upper: (x, y, z) last voxel of the box (included)
        :return: array with the shape of data. It contains the average
                 inside the box and 0 outside it. Points that are moved
                 out of the volume contribute with 0.
        """
        x0, y0, z0 = [int(v) for v in lower]
        x1, y1, z1 = [int(v) for v in upper]
        outData = np.zeros(data.shape, dtype=float)
        box = (slice(z0, z1 + 1), slice(y0, y1 + 1), slice(x0, x1 + 1))
        total = data[box].astype(float)

        # coordinates of the voxels in the box: (z, y, x) grid
        grid = np.meshgrid(np.arange(z0, z1 + 1), np.arange(y0, y1 + 1),
                           np.arange(x0, x1 + 1), indexing='ij')
        z, y, x = (g.astype(float).ravel() for g in grid)
        xyz = np.vstack([x, y, z, np.ones_like(x)])

        for matrix in matrices:
            moved = np.asarray(matrix, dtype=float) @ xyz
            # map_coordinates uses the array index order: (z, y, x)
            total += map_coordinates(
                data, [moved[2], moved[1], moved[0]],
                order=1, mode='constant', cval=0.).reshape(total.shape)

        outData[box] = total / (len(matrices) + 1.)
        return outData

    def _writeChimeraScript(self, inVol, outVol):
        """script to see the results in Chimera"""
        sampling = inVol.getSamplingRate()
        info = self.getInfo()
        bildFileName = os.path.abspath(self._getExtraPath("axis_output.bild"))
        Chimera.createCoordinateAxisFile(150.,
                                         bildFileName=bildFileName,
                                         sampling=sampling)
        boxFileName = os.path.abspath(
            self._getExtraPath("chimera_output.bild"))
        with open(boxFileName, 'w') as f:
            f.write(".transparency 0.8\n")
            # bounding box of the reference atomic structure
            (x0, y0, z0), (x1, y1, z1) = info['boundingBoxA']
            f.write(".color red\n")
            f.write(".box %f %f %f %f %f %f\n" % (x0, y0, z0, x1, y1, z1))
            f.write(".transparency 0.\n")

        with open(self._getExtraPath("chimera_output.cxc"), 'w') as f:
            # axis
            f.write("open %s\n" % bildFileName)
            f.write("cofr 0,0,0\n")  # set center of coordinates
            # input and output 3D maps
            f.write("open %s\n" % os.path.abspath(inVol.getFileName()))
            x, y, z = inVol.getShiftsFromOrigin()
            f.write("volume #2  voxelSize %f origin %0.2f,%0.2f,%0.2f\n" %
                    (sampling, x, y, z))
            f.write("open %s\n" % os.path.abspath(self.outputFileName()))
            x, y, z = outVol.getShiftsFromOrigin()
            f.write("volume #3  voxelSize %f origin %0.2f,%0.2f,%0.2f\n" %
                    (sampling, x, y, z))
            # reference and other atomic structures
            f.write("open %s\n" % os.path.abspath(
                self.atomStructReference.get().getFileName()))
            for aStruct in self.otherAtomStructs:
                f.write("open %s\n" % os.path.abspath(
                    aStruct.get().getFileName()))
            f.write("open %s\n" % boxFileName)
            f.write("view\n")

    # --------------------------- INFO functions ---------------------------
    def _validate(self):
        errors = []
        if self.inputVolume.get() is None:
            errors.append("An input volume is required.")
        if self.atomStructReference.get() is None:
            errors.append("A reference atomic structure is required.")
        others = [p.get() for p in self.otherAtomStructs
                  if p.get() is not None]
        if not others:
            errors.append("At least one more atomic structure is required.")
        start, end = self.rangeStart.get(), self.rangeEnd.get()
        if (start is not None and end is not None and
                start >= 0 and end >= 0 and start > end):
            errors.append("First residue (%d) is larger than last residue "
                          "(%d)." % (start, end))
        if self.expand.get() is not None and self.expand.get() < 0:
            errors.append("The bounding box margin must be >= 0.")
        if errors:
            return errors

        # check the number of chains in each entry and that the alpha
        # carbons, needed to compute the bounding box, are available
        refFn = self.atomStructReference.get().getFileName()
        refHandler = AtomicStructHandler(refFn)
        listOfChains, _ = refHandler.getModelsChains()
        noCA = self._countResiduesWithoutCA(refHandler)
        if noCA:
            errors.append("%d residues of the reference atomic structure "
                          "have no alpha carbon (water, ligands...). Remove "
                          "them (for example extracting the protein chains "
                          "with the 'operator' protocol)." % noCA)

        for aStruct in others:
            atomStructFn = aStruct.getFileName()
            handler = AtomicStructHandler(atomStructFn)
            listOfChains2, _ = handler.getModelsChains()
            if len(listOfChains[0]) != len(listOfChains2[0]):
                errors.append("Number of chains in reference atomic struct"
                              " and atomic struct called %s is different"
                              " %d != %d" % (atomStructFn,
                                             len(listOfChains[0]),
                                             len(listOfChains2[0])))
        return errors

    @staticmethod
    def _countResiduesWithoutCA(handler):
        count = 0
        for chain in handler.getStructure()[0]:
            for residue in chain:
                if 'CA' not in residue:
                    count += 1
        return count

    def _summary(self):
        summary = []
        info = self.getInfo()
        if info is None:
            return summary
        for name, rms in zip(info['names'], info['rms']):
            summary.append("%s: rms %.3f A" % (name, rms))
        if info['clipped']:
            summary.append("The bounding box of the reference atomic "
                           "structure was clipped to the volume.")
        return summary

    def _methods(self):
        return ["The density of the subunits was averaged using the "
                "transformations that superimpose the alpha carbons of "
                "the atomic structures."]
