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
import re
import sys

from pwem.convert.atom_struct import AtomicStructHandler, fromCIFTommCIF
from pwem.objects import AtomStruct
from pwem.protocols import EMProtocol
from pwem.viewers import Chimera
from pyworkflow.protocol.params import (EnumParam,
                                        IntParam,
                                        MultiPointerParam,
                                        PointerParam,
                                        StringParam)


class ProtAtomStrucOperate(EMProtocol):
    """Utilities for handling PDB/mmcif atomic structure files.
Current plugin utilities: (A) add (join) several atomic structures,
(B) extract a chain, or a range of residues of a chain,
(C) renumber the residues of a chain, (D) rename a chain,
(E) extract all the chains, creating one atomic structure per chain"""
    operationsDict = {0: 'addChain',
                      1: 'extractChain',
                      2: 'reNumberChain',
                      3: 'reNameChain',
                      4: 'extractAllChains'}
    operationsDictInv = {value: key for key, value in operationsDict.items()}
    _label = 'operator'
    _program = ""

    def _defineParams(self, form):
        form.addSection(label='Input')
        form.addParam('pdbFileToBeRefined', PointerParam, pointerClass="AtomStruct",
                      label='Atomic Structure 1:', allowsNull=True,
                      important=True,
                      help="Input the reference atomic structure.")
        form.addParam('Operation', EnumParam,
                      choices=[val for key, val in sorted(self.operationsDict.items())],
                      label="Operation:", default=0,
                      help="Select operation to be performed")
        form.addParam('InputAtomStruct2', MultiPointerParam, pointerClass="AtomStruct",
                      label='Atomic Structure 2:', allowsNull=True,
                      condition="Operation == %d" % self.operationsDictInv['addChain'],
                      important=True,
                      help="Input the atomic structures to be added.")
        form.addParam('inputStructureChain', StringParam,
                      condition="Operation == %d or Operation == %d or "
                                "Operation == %d" %
                                (self.operationsDictInv['extractChain'],
                                 self.operationsDictInv['reNumberChain'],
                                 self.operationsDictInv['reNameChain']),
                      label="Chain ", allowsNull=True,
                      help="Select a particular chain of the atomic "
                           "structure. Use the wizard or type the chain id "
                           "(for example A), the first model is used.")
        form.addParam('start', IntParam,
                      condition="Operation == %d" %
                                (self.operationsDictInv['extractChain']),
                      label="Start at residue #", allowsNull=True,
                      default=-1,
                      help="Extract Chain starting at this number of residue. "
                           "-1 = first residue")
        form.addParam('offset', IntParam,
                      condition="Operation == %d" %
                                (self.operationsDictInv['reNumberChain']),
                      label="Offset residue by", allowsNull=True,
                      default=0,
                      help="renumber residues by adding offset value")
        form.addParam('end', IntParam,
                      condition="Operation == %d" % self.operationsDictInv['extractChain'],
                      label="End at residue #", allowsNull=True,
                      default=-1,
                      help="Extract Chain ending at this number of residue."
                           " -1 -> last residue")
        form.addParam('chainName', StringParam,
                      condition="Operation == %d " %
                                (self.operationsDictInv['reNameChain']),
                      label="New Chain name", allowsNull=True,
                      default='',
                      help="Give Chain this new name")

    # --------------------------- INSERT steps functions --------------------
    def _insertAllSteps(self):
        operation = self.operationsDict.get(self.Operation.get())
        structFileName = self.pdbFileToBeRefined.get().getFileName()
        if operation == 'addChain':
            listStructFileName = [aStruct.get().getFileName()
                                  for aStruct in self.InputAtomStruct2]
            self._insertFunctionStep('addChainStep', structFileName,
                                     listStructFileName)
        elif operation in ('extractChain', 'extractAllChains',
                           'reNumberChain', 'reNameChain'):
            self._insertFunctionStep(operation + 'Step', structFileName)
        else:
            raise Exception("ERROR: Invalid operation *%s* I quit" %
                            self.Operation.get())

    # --------------------------- STEPS functions ---------------------------
    @staticmethod
    def parseChain(text):
        """Return {'model': int, 'chain': str} from the value of
        inputStructureChain. It can be the json string produced by the
        wizard, {"model": 0, "chain": "A", "residues": 891}, or just the id
        of a chain of the first model, for example: A"""
        text = (text or '').strip()
        if not text:
            raise ValueError("No chain has been selected.")
        try:
            value = json.loads(text)
        except ValueError:
            value = None
        if isinstance(value, dict) and 'chain' in value:
            return {'model': int(value.get('model', 0)),
                    'chain': str(value['chain'])}
        return {'model': 0, 'chain': text}

    def getChain(self):
        return self.parseChain(self.inputStructureChain.get())

    def reNumberChainStep(self, structFileName):
        outFileName = self._getExtraPath("atomStruct_reNumberedChain.cif")
        aStruct1 = AtomicStructHandler(structFileName)
        chain = self.getChain()
        aStruct1.renumberChain(chainID=chain['chain'],
                               offset=self.offset.get(),
                               modelID=chain['model'],
                               filename=outFileName)
        self.createOutputStep(outFileName)

    def reNameChainStep(self, structFileName):
        outFileName = self._getExtraPath("atomStruct_reNamedChain.cif")
        aStruct1 = AtomicStructHandler(structFileName)
        chain = self.getChain()
        aStruct1.renameChain(chainID=chain['chain'],
                             newChainName=self.chainName.get(),
                             modelID=chain['model'],
                             filename=outFileName)
        self.createOutputStep(outFileName)

    def addChainStep(self, structFileName, listStructFileName):
        outFileName = self._getExtraPath("atomStruct_addChain.cif")
        aStruct1 = AtomicStructHandler(structFileName)
        self.info("Adding to Atomic Struct {}".format(structFileName))
        for fileName in listStructFileName:
            self.info("AddingStruct {}".format(fileName))
            aStruct1.addStruct(fileName, outFileName)
        self.createOutputStep(outFileName, twoRelations=True)

    def extractChainStep(self, structFileName):
        outFileName = self._getExtraPath("atomStruct_extractChain.cif")
        aStruct1 = AtomicStructHandler(structFileName)
        chain = self.getChain()
        end = self.end.get()
        if end == -1:
            end = sys.maxsize

        aStruct1.extractChain(chainID=chain['chain'],
                              start=self.start.get(),
                              end=end,
                              modelID=chain['model'],
                              filename=outFileName)
        self.createOutputStep(outFileName)

    def extractAllChainsStep(self, structFileName):
        outFileName = self._getExtraPath("atomStruct_extractChain_%s.cif")
        aStruct1 = AtomicStructHandler(structFileName)
        listOfChains, _ = aStruct1.getModelsChains()
        for model, chainDic in listOfChains.items():
            for chainID in chainDic:
                chainIDStr = str(chainID)
                aStruct1.extractChain(modelID=model, chainID=chainIDStr,
                                      start=-1, end=sys.maxsize,
                                      filename=outFileName % chainIDStr)
                self.createOutputStep(outFileName % chainIDStr,
                                      suffix=chainIDStr)

    def createOutputStep(self, outFileName, twoRelations=False, suffix=''):
        outFileName = os.path.abspath(outFileName)
        pdb = AtomStruct()
        pdb.setFileName(outFileName)
        # MM: to get appropriate cif files to be visualize with Chimera
        # Transform the output cif file in mmcif
        log = self._log
        fromCIFTommCIF(outFileName, outFileName, log)

        if suffix == "":
            self._defineOutputs(outputPdb=pdb)
        else:
            # the name of an attribute can not have strange characters
            name = 'outputPdb_chain%s' % re.sub(r'\W', '_', suffix)
            self._defineOutputs(**{name: pdb})
        self._defineSourceRelation(self.pdbFileToBeRefined, pdb)
        if twoRelations:
            for aStruct in self.InputAtomStruct2:
                self._defineSourceRelation(aStruct, pdb)
        self._writeChimeraScript()

    # --------------------------- UTILS functions ------------------
    def _writeChimeraScript(self):
        """Chimera script to see the outputs. It is written from scratch
        each time, so it is right even if a step is repeated."""
        bildFileName = os.path.abspath(self._getExtraPath("axis_output.bild"))
        Chimera.createCoordinateAxisFile(150.,
                                         bildFileName=bildFileName,
                                         sampling=1.)
        with open(self._getExtraPath("chimera_output.cxc"), 'w') as f:
            f.write("open %s\n" % bildFileName)
            f.write("cofr 0,0,0\n")  # set center of coordinates
            for _, output in self.iterOutputAttributes(AtomStruct):
                f.write("open %s\n" % os.path.abspath(output.getFileName()))
            f.write("view\n")

    def _validate(self):
        errors = []
        pdb = self.pdbFileToBeRefined.get()
        if pdb is None:
            return ["An input atomic structure is required."]
        operation = self.operationsDict.get(self.Operation.get())

        if operation == 'addChain':
            if not [p for p in self.InputAtomStruct2 if p.get() is not None]:
                errors.append("Select at least one atomic structure to add.")
        elif operation in ('extractChain', 'reNumberChain', 'reNameChain'):
            try:
                chain = self.getChain()
            except ValueError as e:
                errors.append(str(e))
                chain = None
            fileName = pdb.getFileName()
            if chain is not None and fileName and os.path.exists(fileName):
                chains, _ = AtomicStructHandler(fileName).getModelsChains()
                available = [str(c) for c in chains.get(chain['model'], {})]
                if chain['chain'] not in available:
                    errors.append("Chain %s of model %d not found. Available "
                                  "chains: %s" % (chain['chain'],
                                                  chain['model'],
                                                  ", ".join(available)))
            if operation == 'extractChain':
                start, end = self.start.get(), self.end.get()
                if (start is not None and end is not None and
                        end != -1 and start > end):
                    errors.append("Start residue (%d) is larger than the end "
                                  "residue (%d)." % (start, end))
            if operation == 'reNameChain':
                if not (self.chainName.get() or '').strip():
                    errors.append("Give the new name of the chain.")
        return errors

    def _summary(self):
        summary = []
        operation = self.operationsDict.get(self.Operation.get())
        if operation is not None:
            summary.append("Operation: %s" % operation)
        return summary

    def _citations(self):
        return ['Cock2009']
