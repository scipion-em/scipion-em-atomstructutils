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
import numpy as np

from pwem.constants import (SYM_I222, SYM_I222r, SYM_In25, SYM_In25r,
                            SYM_I2n3, SYM_I2n3r, SYM_I2n5, SYM_I2n5r,
                            SCIPION_SYM_NAME)
from pwem.convert.atom_struct import AtomicStructHandler, fromCIFTommCIF
from pwem.convert.symmetry import Icosahedron
from pwem.objects import AtomStruct
from pwem.protocols import EMProtocol
from pyworkflow.protocol.params import EnumParam, PointerParam

# icosahedral symmetries, in the order of the form
ICOSAHEDRAL_SYMMETRIES = [SYM_I222, SYM_I222r, SYM_In25, SYM_In25r,
                          SYM_I2n3, SYM_I2n3r, SYM_I2n5, SYM_I2n5r]
LOCAL_SYM_NAME = {SYM_I222: 'I1', SYM_I222r: 'I2', SYM_In25: 'I3',
                  SYM_In25r: 'I4', SYM_I2n3: 'I5', SYM_I2n3r: 'I6',
                  SYM_I2n5: 'I7', SYM_I2n5r: 'I8'}
# text of the choices: I1 (I222), I2 (I222r)...
SYMMETRY_CHOICES = ["%s (%s)" % (LOCAL_SYM_NAME[sym], SCIPION_SYM_NAME[sym])
                    for sym in ICOSAHEDRAL_SYMMETRIES]
SYMMETRY_HELP = ("See https://github.com/I2PC/xmipp-portal/wiki/Symmetry "
                 "for a description of the symmetry groups.")


class ProtAtomStrucConvertSymmetry(EMProtocol):
    """Rotate an atomic structure that follows one icosahedral symmetry
    convention to another icosahedral convention (a change of the
    system of coordinates)."""
    _label = 'convert_sym'
    _program = ""
    _possibleOutputs = {'rotatedAtomStruct': AtomStruct}

    def _defineParams(self, form):
        form.addSection(label='Input')
        form.addParam('pdbFileToBeRefined', PointerParam, pointerClass="AtomStruct",
                      label='Atomic Structure:', allowsNull=True,
                      important=True,
                      help="Input the atomic structure to be modified.")

        form.addParam('originSymmetryGroup', EnumParam,
                      choices=SYMMETRY_CHOICES,
                      default=ICOSAHEDRAL_SYMMETRIES.index(SYM_I222r),
                      label="Origin symmetry",
                      help="Select the current symmetry of your atomic "
                           "structure.\n" + SYMMETRY_HELP)

        form.addParam('targetSymmetryGroup', EnumParam,
                      choices=SYMMETRY_CHOICES,
                      default=ICOSAHEDRAL_SYMMETRIES.index(SYM_I222),
                      label="Target symmetry",
                      help="Select the desired symmetry of your atomic "
                           "structure.\n" + SYMMETRY_HELP)

    # --------------------------- INSERT steps functions --------------------
    def _insertAllSteps(self):
        origSym = ICOSAHEDRAL_SYMMETRIES[self.originSymmetryGroup.get()]
        targetSym = ICOSAHEDRAL_SYMMETRIES[self.targetSymmetryGroup.get()]
        self._insertFunctionStep('applyTransformationStep', origSym, targetSym)

    def applyTransformationStep(self, origSym, targetSym):
        matrix = self.getTransformationMatrix(origSym, targetSym)

        originAtomStructFn = self.pdbFileToBeRefined.get().getFileName()
        targetAtomStructFn = self._getExtraPath("outPutAtomStruct.cif")
        self.rotateAtomStruct(inAtomStructFn=originAtomStructFn,
                              outAtomStructFn=targetAtomStructFn,
                              matrix=matrix)
        self.createOutputStep(targetSym, targetAtomStructFn)

    def getTransformationMatrix(self, origin, target):
        "compute matrix that converts between two icosahedal simmetries"
        ico = Icosahedron(orientation=SCIPION_SYM_NAME[origin][1:])
        matrix = ico.coordinateSystemTransform(SCIPION_SYM_NAME[origin][1:],
                                               SCIPION_SYM_NAME[target][1:])
        return np.array(matrix)

    def rotateAtomStruct(self, inAtomStructFn, outAtomStructFn, matrix):
        "apply rotation matrix to input atomic structure"

        atSH = AtomicStructHandler(inAtomStructFn)
        atSH.transform(matrix)
        atSH.write(outAtomStructFn)

    def createOutputStep(self, targetSym, targetAtomStructFn):
        """ save new atomic structure"""
        pdb = AtomStruct()
        pdb.setFileName(targetAtomStructFn)
        # MM: to get appropriate cif files to be visualize with Chimera
        # Transform the output cif file in mmcif
        log = self._log
        fromCIFTommCIF(pdb.getFileName(), pdb.getFileName(), log)
        self._defineOutputs(rotatedAtomStruct=pdb)
        self._defineSourceRelation(self.pdbFileToBeRefined, pdb)

    # --------------------------- INFO functions ------------------
    def _validate(self):
        errors = []
        if self.pdbFileToBeRefined.get() is None:
            errors.append("An input atomic structure is required.")
        return errors

    def _summary(self):
        origin = SYMMETRY_CHOICES[self.originSymmetryGroup.get()]
        target = SYMMETRY_CHOICES[self.targetSymmetryGroup.get()]
        summary = ["Symmetry convention changed from %s to %s." %
                   (origin, target)]
        if self.originSymmetryGroup.get() == self.targetSymmetryGroup.get():
            summary.append("Origin and target are the same: the output is "
                           "a copy of the input.")
        return summary

    def _citations(self):
        return ['Cock2009']
