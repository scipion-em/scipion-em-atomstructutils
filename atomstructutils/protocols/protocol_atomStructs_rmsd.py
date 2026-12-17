# **************************************************************************
# *
# * Authors: Daniel Del Hoyo (ddelhoyo@cnb.csic.es)
# *
# * Unidad de  Bioinformatica of Centro Nacional de Biotecnologia , CSIC
# *
# * This program is free software; you can redistribute it and/or modify
# * it under the terms of the GNU General Public License as published by
# * the Free Software Foundation; either version 3 of the License, or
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

import os, shutil
import json
import numpy as np
import itertools

from pyworkflow.protocol.params import FloatParam, PointerParam, EnumParam, BooleanParam, \
    STEPS_PARALLEL, StringParam
from pyworkflow.object import Float, String
from pwem.protocols import EMProtocol
from pwem.convert.atom_struct import toPdb, toCIF, AtomicStructHandler, addScipionAttribute
from pwem.objects import AtomStruct, SetOfAtomStructs

class ProtRMSDAtomStructs(EMProtocol):
    """
    Protocol to calculate the RMSD between all pairs of atom structures in a set of them.
    It calculates the overall RMSD for all of them and for each of their residues to validate
    their associated volume
    """

    _label = 'RMSD atomic structures'
    _ATTRNAME = 'perResidueRMSD'
    _OUTNAME = 'outputAtomStructs'
    _possibleOutputs = {_OUTNAME: SetOfAtomStructs}

    def __init__(self, **kwargs):
        EMProtocol.__init__(self, **kwargs)
        self.stepsExecutionMode = STEPS_PARALLEL

    # -------------------------- DEFINE param functions -----------------------
    def _defineParams(self, form):
        form.addSection(label='Input')
        form.addParam('inputStructureSet', PointerParam,
                      pointerClass="SetOfAtomStructs", allowsNull=False,
                      label='Input atomic structures.',
                      help="Set the atomic structure to be processed.\n"
                           "Supported formats are PDB or mmCIF; this last one"
                           " is especially useful for very large structures.")
        form.addParam('chains', StringParam, default='',
                      label='Chains to perform the RMSD on: ',
                      help='Comma-separated chains to perform the RMSD on.\nIf empty, all chains will be used')

        group = form.addGroup('Atoms')
        group.addParam('considerAtoms', EnumParam, default=0,
                       choices=['CA', 'BackBone', 'All'], label='Atoms to take into account: ',
                       help='Atoms to use in the RMSD calculation')
        group.addParam('weightbb', FloatParam, default=1.0,
                       label='Backbone weight: ', condition='considerAtoms==2',
                       help='Weight of the backbone atoms. The coordinates of '
                            'the backbone atoms are multiplied by this '
                            'weight and the coordinates of the other atoms '
                            'by 1/weight.')
        group.addParam('hydrogen', BooleanParam, default=False,
                       label='Consider hydrogens: ',
                       help='Consider hydrogens into calculation')

        form.addParallelSection(threads=4, mpi=1)

    # --------------------------- INSERT steps functions ---------------
    def _insertAllSteps(self):
        convId = self._insertFunctionStep('convertInputStep', prerequisites=[])

        rmsdIds = []
        for index, (fnA, fnB) in enumerate(
                itertools.combinations(self.getInputFileNames(), 2)):
            rmsdIds.append(self._insertFunctionStep('calculateRMSDStep',
                                                    index, fnA, fnB,
                                                    prerequisites=[convId]))

        self._insertFunctionStep('createOutputStep', prerequisites=rmsdIds)

    # --------------------------- STEPS functions ----------------------------
    def convertInputStep(self):
        for inFn in self.getInputFileNames():
            outFn = self.getConvertedFile(inFn)
            if os.path.splitext(inFn)[1].lower() in ('.pdb', '.ent'):
                shutil.copy(inFn, outFn)
            else:
                toPdb(os.path.abspath(inFn), outFn)

    def calculateRMSDStep(self, index, fnA, fnB):
        """Compute the RMSD between two structures. The result is saved in
        a file (one per pair) so it does not depend on the state of the
        protocol object, steps may run in different processes."""
        pdbFiles = self.getConvertedFile(fnA), self.getConvertedFile(fnB)

        if self.chains.get().strip() == '':
            chainlist = None
        else:
            chainlist = [c.strip() for c in self.chains.get().split(',')]
        P, Pres, Preslist = get_coordinates(pdbFiles[0], self.hydrogen.get(),
                                            chainlist, self.getRMSDAtoms(),
                                            self.weightbb.get())
        Q, Qres, Qreslist = get_coordinates(pdbFiles[1], self.hydrogen.get(),
                                            chainlist, self.getRMSDAtoms(),
                                            self.weightbb.get())
        # checking that files have same number of residues
        if len(Pres) != len(Qres):
            raise ValueError(
                "Files [%s, %s] do not have the same number of residues, "
                "%i vs. %i" % (pdbFiles[0], pdbFiles[1], len(Pres), len(Qres)))

        # Calculate per-residue RMSD
        per_res_rmsd = [float(rmsd(np.asarray(res1), np.asarray(res2)))
                        for res1, res2 in zip(Pres, Qres)]

        # Calculate overall RMSD
        rmsdval = float(rmsd(P, Q))
        print("RMSD %s to %s: %.4f" % (os.path.basename(pdbFiles[0]),
                                       os.path.basename(pdbFiles[1]),
                                       rmsdval))
        with open(self._getPairFileName(index), 'w') as f:
            json.dump({'files': [fnA, fnB],
                       'rmsd': rmsdval,
                       'perResidueRMSD': per_res_rmsd,
                       'residues': Preslist}, f)

    def createOutputStep(self):
        outStructFileBase = self._getPath('{}.cif')
        results = self._readPairResults()
        overFinalRMSD = np.mean([r['rmsd'] for r in results])
        print("Overall RMSD:", overFinalRMSD)
        rmsdAttrDic = self.getRMSDAttributeDic(results)

        ASH = AtomicStructHandler()
        outSet = SetOfAtomStructs.create(self._getPath())
        for AS in self.inputStructureSet.get():
            outStructFileName = outStructFileBase.format(os.path.splitext(os.path.basename(AS.getFileName()))[0])
            inpAS = toCIF(AS.getFileName(), self._getTmpPath('inputStruct.cif'))
            cifDic = ASH.readLowLevel(inpAS)
            cifDic = addScipionAttribute(cifDic, rmsdAttrDic, self._ATTRNAME)
            ASH._writeLowLevel(outStructFileName, cifDic)

            outAS = AS.clone()
            outAS.setFileName(outStructFileName)
            outSet.append(outAS.clone())

        outSet.overallRMSD = Float(overFinalRMSD)
        self._defineOutputs(**{self._OUTNAME:outSet})


    # --------------------------- INFO functions ------------------------------
    def _validate(self):
        errors = []
        structs = self.inputStructureSet.get()
        if structs is None:
            return ["An input set of atomic structures is required."]
        names = [os.path.basename(fn) for fn in self.getInputFileNames()]
        if len(names) < 2:
            errors.append("At least two atomic structures are needed to "
                          "compute the RMSD.")
        if len(set(names)) != len(names):
            errors.append("Some atomic structures have the same file name "
                          "(without directory), they must be different.")
        return errors

    def _summary(self):
        outSet = getattr(self, self._OUTNAME, None)
        if outSet is None or not hasattr(outSet, 'overallRMSD'):
            return ["Overall RMSD not yet computed"]
        return ['Overall RMSD: {:.4f}'.format(float(outSet.overallRMSD))]

    # --------------------------- UTILS functions ----------------------------
    def getInputFileNames(self):
        fns = []
        for AS in self.inputStructureSet.get():
            fns.append(AS.getFileName())
        return fns
    
    def getConvertedFile(self, inFile):
        """pdb file, in the extra folder, that corresponds to inFile"""
        name = os.path.splitext(os.path.basename(inFile))[0]
        return self._getExtraPath(name + '.pdb')

    def _getPairFileName(self, index):
        return self._getExtraPath('rmsd_pair_%04d.json' % index)

    def _readPairResults(self):
        """results saved by calculateRMSDStep, ordered by pair"""
        results = []
        index = 0
        while os.path.exists(self._getPairFileName(index)):
            with open(self._getPairFileName(index)) as f:
                results.append(json.load(f))
            index += 1
        return results

    def getRMSDAtoms(self):
        if self.considerAtoms.get() == 0:
            return 'CA'
        elif self.considerAtoms.get() == 1:
            return 'full'
        else:
            return None

    def getRMSDAttributeDic(self, results):
        '''Return a dictionary with {spec: value}
        "spec" should be a chimera specifier'''
        # mean over all the pairs of the per-residue RMSD
        combinedResAvgs = np.mean([r['perResidueRMSD'] for r in results],
                                  axis=0)
        # residues of the first pair (all the structures have the same ones)
        resList = results[0]['residues']
        attrDic = {}
        for i, value in enumerate(combinedResAvgs):
            resId = '{}:{}'.format(resList[i][4], resList[i][5:].strip())
            attrDic[resId] = str(round(float(value), 4))
        return attrDic


def rmsd(V, W):
    """
    Calculate Root-mean-square deviation from two sets of vectors V and W.
    """
    D = len(V[0])
    N = len(V)
    rmsd = 0.0
    for v, w in zip(V, W):
        rmsd += sum([(v[i] - w[i]) ** 2.0 for i in range(D)])
    return np.sqrt(rmsd / N)


def get_coordinates(filename, hydrogen, chain=None, backbone=None, weight=1.0):
    """
    Get coordinates from the first chain in a pdb file
    and return a vectorset with all the coordinates.
    """
    atomlist = ["C", "N", "O", "S", "P"]
    if hydrogen:
        atomlist.append("H")

    x_column = None
    V = []

    # resarray contains the coordinates
    resarray = []

    # reslist contains the residue name and number
    reslist = []

    prevres = ""
    with open(filename) as f:
        lines = f.readlines()
        for line in lines:
            #			if line.startswith("TER") or line.startswith("END"):
            if line.startswith("END"):
                break
            if line.startswith("ATOM"):
                # establish backbone atoms
                backatoms = ['N', 'CA', 'C', 'O']

                # if specific chain is specified, only process that chain
                if chain is not None:
                    if line[21] not in chain: continue

                # see if it's a nucleic acid
                if backbone == 'CA': backatoms = ['CA']
                if line[17:20].strip() in ['DA', 'DC', 'DG', 'DT', 'DI', 'A', 'C', 'G', 'U', 'I']:
                    # add P for RNA/DNA
                    backatoms = ["P", "OP1", "OP2", "O3'", "O5'", "C3'", "C4'", "C5'"]
                    if backbone == 'CA': backatoms = ["C3'", "C4'"]
                tokens = line.split()
                # Try to get the residue
                try:
                    res = line[17:27]
                    # if moved to next residue:
                    if res != prevres:
                        reslist.append(res)
                        if prevres != "":
                            resarray.append(presarray)
                        presarray = []
                        prevres = res
                except Exception:
                    raise ValueError("Error parsing residue type for the "
                                     "following line: \n%s" % line)
                # Try to get the atomtype
                try:
                    atom = tokens[-1][0]
                    if atom not in atomlist: continue

                    # check if a backbone atom
                    multiplier = weight
                    if line[12:16].strip() not in backatoms:
                        if backbone is not None: continue
                        multiplier = 1.0 / weight

                except Exception:
                    raise ValueError("Error parsing atomtype for the "
                                     "following line: \n%s" % line)

                try:
                    x = line[30:38]
                    y = line[38:46]
                    z = line[46:54]
                    V.append(np.asarray([x, y, z], dtype=float) * multiplier)
                    presarray.append(np.asarray([x, y, z], dtype=float) * multiplier)
                except Exception:
                    raise ValueError("Error parsing input for the "
                                     "following line: \n%s" % line)
        resarray.append(presarray)

    V = np.asarray(V)
    return V, resarray, reslist