# **************************************************************************
# *
# * Authors:     Roberto Marabini (roberto@cnb.csic.es)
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
from pwem.protocols import EMProtocol

# create form
#  Input: (a) Atomic Structure or (b) coordenates single atom
#  Optional input volume to display as backgound
#  Parameters: Symmetry group of the atomic structure
# may be local symmetry or helical symmetry or 2 helical symmetry
# output symmetriced atomic structure
# viewer with symmetriced atomic structure and volume
import pwem.convert as emconv
import pwem.constants as emcts
from pwem.objects import AtomStruct
from pwem.convert.symmetry import (Cyclic, Dihedral, Tetrahedral,
    Octahedral, Icosahedron, Helical)
from pyworkflow.protocol.params import (EnumParam,
                                        IntParam,
                                        FloatParam,
                                        MultiPointerParam,
                                        PointerParam,
                                        StringParam,
                                        LEVEL_ADVANCED)

from pwem.constants import (SYM_CYCLIC, SYM_DIHEDRAL_X, SYM_DIHEDRAL_Y,
                            SYM_TETRAHEDRAL, SYM_TETRAHEDRAL_Z3,
                            SYM_TETRAHEDRAL_Z3R, SYM_OCTAHEDRAL,
                            SYM_HELICAL, SYM_I222, SYM_I222r, SYM_In25, SYM_In25r,
                            SYM_I2n3, SYM_I2n3r, SYM_I2n5, SYM_I2n5r,
                            SCIPION_SYM_NAME)
import numpy as np
import copy
from pwem.convert.atom_struct import AtomicStructHandler, fromCIFTommCIF

# Symmetry groups offered in the form. The position in this list is the
# value stored in the EnumParam; the list gives the pwem constant.
SUPPORTED_SYMMETRIES = [SYM_CYCLIC, SYM_DIHEDRAL_X, SYM_DIHEDRAL_Y,
                        SYM_TETRAHEDRAL, SYM_TETRAHEDRAL_Z3,
                        SYM_TETRAHEDRAL_Z3R, SYM_OCTAHEDRAL,
                        SYM_I222, SYM_I222r, SYM_In25, SYM_In25r,
                        SYM_I2n3, SYM_I2n3r, SYM_I2n5, SYM_I2n5r,
                        SYM_HELICAL]
SCIPION_SYM_NAME_LIST = [SCIPION_SYM_NAME[sym] for sym in SUPPORTED_SYMMETRIES]
# symmetries that need an order n
ORDER_SYMMETRIES = (SYM_CYCLIC, SYM_DIHEDRAL_X, SYM_DIHEDRAL_Y)
# enum indexes of the symmetries that need an order n
ORDER_ENUM_INDEXES = [SUPPORTED_SYMMETRIES.index(sym)
                      for sym in ORDER_SYMMETRIES]
HELICAL_ENUM_INDEX = SUPPORTED_SYMMETRIES.index(SYM_HELICAL)


class ProtAtomStructApplySymmetry(EMProtocol):
    _label = 'apply_sym'
    _program = ""

    def _defineParams(self, form):
        form.addSection(label='Input')
        form.addParam('pdbFileToBeRefined',
                      PointerParam,
                      pointerClass="AtomStruct",
                      label='Atomic Structure:',
                      allowsNull=True,
                      important=True,
                      help="Input the atomic structure to be modified.")

        form.addParam('symmetryGroup', EnumParam,
                      choices=SCIPION_SYM_NAME_LIST,
                      default=SUPPORTED_SYMMETRIES.index(SYM_CYCLIC),
                      label="Symmetry",
                      help="Select the symmetry to be applied to your atomic structure.\n"
                           "See https://github.com/I2PC/xmipp-portal/wiki/Symmetry "
                           "for a description of the symmetry groups."
                      )

        form.addParam('symmetryOrder', IntParam, default=1,
                      condition=' or '.join('symmetryGroup==%d' % i
                                            for i in ORDER_ENUM_INDEXES),
                      label='Symmetry Order',
                      help='Order of cyclic/dihedral symmetry.')

        form.addParam('helicalRise', FloatParam, default=0.,
                      condition='symmetryGroup==%d' % HELICAL_ENUM_INDEX,
                      label='Helical rise (A)',
                      help='Rise per subunit along the helical axis (z), '
                           'in Angstroms.')

        form.addParam('helicalAngle', FloatParam, default=0.,
                      condition='symmetryGroup==%d' % HELICAL_ENUM_INDEX,
                      label='Helical twist (deg)',
                      help='Rotation per subunit around the helical axis '
                           '(z), in degrees.')

        form.addParam('helicalRepeats', IntParam, default=1,
                      condition='symmetryGroup==%d' % HELICAL_ENUM_INDEX,
                      label='Helical repeats',
                      help='Number of repeats generated on each side of the '
                           'input structure. 2*n+1 copies are created: the '
                           'input structure plus n copies in each direction '
                           'along the helical axis.')

    # --------------------------- INSERT steps functions --------------------
    def _insertAllSteps(self):
        sym = self.symmetryGroup.get()
        self._insertFunctionStep('applyTransformationStep', sym)

    def applyTransformationStep(self, sym):
        matrices = self.getTransformationMatrices(sym)
        self.info("Selected symmetry: %s, %d copies" %
                  (SCIPION_SYM_NAME[SUPPORTED_SYMMETRIES[sym]], len(matrices)))
        atomStructFn = self.pdbFileToBeRefined.get().getFileName()
        outAtomStructFn = self._getExtraPath('sym_atomstruct.cif')

        self.rotateAtomStruct(inAtomStructFn=atomStructFn,
                              outAtomStructFn=outAtomStructFn,
                              matrices=matrices)
        self.createOutputStep(outAtomStructFn)

    def getTransformationMatrices(self, sym):
        """get symmetry matrices for selected symmetry
        :param sym: value of the symmetryGroup EnumParam (index in
                    SUPPORTED_SYMMETRIES)
        :return: array (N, 4, 4) with the symmetry matrices
        """
        symConstant = SUPPORTED_SYMMETRIES[sym]
        if symConstant == SYM_HELICAL:
            return emconv.getSymmetryMatrices(
                sym=symConstant,
                n=self.helicalRepeats.get(),
                rise=self.helicalRise.get(),
                angle=self.helicalAngle.get(),
                axis=(0, 0, 1))
        if symConstant in ORDER_SYMMETRIES:
            order = self.symmetryOrder.get()
        else:
            order = 1  # ignored by the other symmetries
        return emconv.getSymmetryMatrices(sym=symConstant, n=order)

    def rotateAtomStruct(self, inAtomStructFn, outAtomStructFn, matrices):
        """Create a new atomic structure that contains one copy of the
        input structure for each matrix (p' = M p, coordinates in A).
        Chains of the copies that clash with already existing chain ids
        are renamed. Only the first model of the input is replicated."""
        atSHBase = AtomicStructHandler(inAtomStructFn)
        if len(atSHBase.structure) > 1:
            self.warning("The input has %d models, only the first one is "
                         "replicated." % len(atSHBase.structure))
        # the output starts with the copy generated by the first matrix, so
        # the input structure is never duplicated
        atSHOut = AtomicStructHandler(inAtomStructFn)
        atSHOut.transform(matrices[0])

        for matrix in matrices[1:]:
            atSH = AtomicStructHandler()
            atSH.structure = copy.deepcopy(atSHBase.structure)
            atSH.type = atSHBase.type
            atSH._readDone = True
            atSH.transform(matrix)
            # rename chains that are already in the output
            atSHOut._renameChainsIfNeed(atSH.structure)
            for chain in list(atSH.structure[0]):
                chain.detach_parent()
                atSHOut.structure[0].add(chain)

        atSHOut.write(outAtomStructFn)

    def createOutputStep(self, targetAtomStructFn):
        """ save new atomic structure"""
        pdb = AtomStruct()
        pdb.setFileName(targetAtomStructFn)
        # MM: to get appropriate cif files to be visualize with Chimera
        # Transform the output cif file in mmcif
        log = self._log
        fromCIFTommCIF(pdb.getFileName(), pdb.getFileName(), log)
        self._defineOutputs(symmetrizedAtomStruct=pdb)
        self._defineSourceRelation(self.pdbFileToBeRefined, pdb)

    # --------------------------- UTILS functions ------------------

    def _validate(self):
        errors = []
        if self.pdbFileToBeRefined.get() is None:
            errors.append("An input atomic structure is required.")
        symConstant = SUPPORTED_SYMMETRIES[self.symmetryGroup.get()]
        if symConstant in ORDER_SYMMETRIES:
            order = self.symmetryOrder.get()
            if order is None or order < 1:
                errors.append("The symmetry order must be >= 1.")
        elif symConstant == SYM_HELICAL:
            repeats = self.helicalRepeats.get()
            if repeats is None or repeats < 0:
                errors.append("The number of helical repeats must be >= 0.")
            elif (repeats > 0 and not self.helicalRise.get() and
                  not self.helicalAngle.get()):
                errors.append("Helical rise and twist are both 0: all the "
                              "copies would be at the same place.")
        return errors

    def _summary(self):
        summary = []
        if self.isFinished() or hasattr(self, 'symmetrizedAtomStruct'):
            symConstant = SUPPORTED_SYMMETRIES[self.symmetryGroup.get()]
            summary.append("Symmetry %s: %d copies of the input atomic "
                           "structure." %
                           (SCIPION_SYM_NAME[symConstant],
                            len(self.getTransformationMatrices(
                                self.symmetryGroup.get()))))
        return summary

    def _methods(self):
        return ["The atomic structure was symmetrized, creating the "
                "symmetry-related copies of the input model."]
