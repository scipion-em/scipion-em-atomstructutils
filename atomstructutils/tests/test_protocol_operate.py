# ***************************************************************************
# * Authors:    Marta Martinez (mmmtnez@cnb.csic.es)
# *             Roberto Marabini (roberto@cnb.csic.es)
# *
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
# ***************************************************************************/

# protocol to test the operation on PDB files
import os
import shutil
import tempfile
from os.path import exists
from collections import Counter

from atomstructutils.protocols import ProtAtomStrucOperate
from pyworkflow.tests import BaseTest, setupTestProject
from pwem.protocols.protocol_import import ProtImportPdb
from pwem.convert.atom_struct import AtomicStructHandler

import numpy as np
from Bio.PDB.Atom import Atom
from Bio.PDB.Chain import Chain
from Bio.PDB.Model import Model
from Bio.PDB.Residue import Residue
from Bio.PDB.Structure import Structure
from Bio.PDB.mmcifio import MMCIFIO


class TestImportBase(BaseTest):
    @classmethod
    def setUpClass(cls):
        setupTestProject(cls)

class TestOperate(TestImportBase):
    #import 2 proteins

    def _importStructurePDB(self, pdbID):
        args = {'inputPdbData': ProtImportPdb.IMPORT_FROM_ID,
                'pdbId': pdbID
                }
        protImportPDB = self.newProtocol(ProtImportPdb, **args)
        protImportPDB.setObjLabel('import structure\n %s' % pdbID)
        self.launchProtocol(protImportPDB)
        self.assertTrue(protImportPDB.outputPdb.getFileName())
        return protImportPDB.outputPdb

    def testAddChain(self):
        pdb1 = self._importStructurePDB('1P30') # A
        pdb2 = self._importStructurePDB('5NI1') # A, B, C, D
        pdb3 = self._importStructurePDB('1J77') # A
        _dictOperations = ProtAtomStrucOperate.operationsDictInv
        args = {'pdbFileToBeRefined': pdb1,
                'InputAtomStruct2': [pdb2, pdb3],
                'Operation': _dictOperations['addChain']
                }

        protAtomStrucOperate = self.newProtocol(ProtAtomStrucOperate, **args)
        protAtomStrucOperate.setObjLabel('add atom structs')
        self.launchProtocol(protAtomStrucOperate)
        outPutPDB = protAtomStrucOperate.outputPdb.getFileName()

        # check file exists
        self.assertTrue(exists(protAtomStrucOperate.outputPdb.getFileName()),
                        "Filename {} does not exists".format(outPutPDB))

        aSH = AtomicStructHandler(outPutPDB)
        chains = [chain.id for chain in aSH.getStructure().get_chains()]
        goal = ['A', 'A002', 'B', 'C', 'D', 'A003']
        self.assertTrue(Counter(chains) == Counter(goal),
                        "{} != {}".format(chains, goal))

        # atoms are OK
        aSH1 = AtomicStructHandler(pdb1.getFileName())
        aSH2 = AtomicStructHandler(pdb2.getFileName())
        aSH3 = AtomicStructHandler(pdb3.getFileName())
        #
        atomsNum1 = len([atom.id for atom in aSH1.getStructure().get_atoms()])
        atomsNum2 = len([atom.id for atom in aSH2.getStructure().get_atoms()])
        atomsNum3 = len([atom.id for atom in aSH3.getStructure().get_atoms()])
        atomsNumT = len([atom.id for atom in aSH.getStructure().get_atoms()])
        self.assertEqual(atomsNum1 + atomsNum2 + atomsNum3, atomsNumT)


    def testExtractChain(self):
        pdb1 = self._importStructurePDB('1P30') # A, B, C
        _dictOperations = ProtAtomStrucOperate.operationsDictInv
        args = {'pdbFileToBeRefined': pdb1,
                'Operation': _dictOperations['extractChain'],
                'inputStructureChain': '{"model": 0, "chain": "A", "residues": 891}',
                'start': 0,
                'end': 20
                }

        protAtomStrucExtractChain = self.newProtocol(ProtAtomStrucOperate, **args)
        self.launchProtocol(protAtomStrucExtractChain)
        aSH2 = AtomicStructHandler()
        outFileName = protAtomStrucExtractChain.outputPdb.getFileName()
        aSH2.read(outFileName)
        atomsNumT = len([atom.id for atom in aSH2.getStructure().get_atoms()])
        self.assertEqual(122, atomsNumT)

    def testRenumberChain(self):
        pdb1 = self._importStructurePDB('1P30') # A
        _dictOperations = ProtAtomStrucOperate.operationsDictInv
        args = {'pdbFileToBeRefined': pdb1,
                'Operation': _dictOperations['reNumberChain'],
                'inputStructureChain': '{"model": 0, "chain": "A", "residues": 891}',
                'offset': 5
                }

        protAtomStrucExtractChain = self.newProtocol(ProtAtomStrucOperate, **args)
        self.launchProtocol(protAtomStrucExtractChain)
        aSH2 = AtomicStructHandler()
        outFileName = protAtomStrucExtractChain.outputPdb.getFileName()
        aSH2.read(outFileName)
        atomsNumT = len([atom.id for atom in aSH2.getStructure().get_atoms()])
        self.assertEqual(7304, atomsNumT)

    def testRenameChain(self):
        pdb1 = self._importStructurePDB('5NI1') # A, B, C
        _dictOperations = ProtAtomStrucOperate.operationsDictInv
        args = {'pdbFileToBeRefined': pdb1,
                'Operation': _dictOperations['reNameChain'],
                'inputStructureChain': '{"model": 0, "chain": "B", "residues": 146}',
                'chainName': 'AA'
                }

        protAtomStrucExtractChain = self.newProtocol(ProtAtomStrucOperate, **args)
        self.launchProtocol(protAtomStrucExtractChain)
        aSH2 = AtomicStructHandler()
        outFileName = protAtomStrucExtractChain.outputPdb.getFileName()
        aSH2.read(outFileName)
        atomsNumT = len([atom.id for atom in aSH2.getStructure().get_atoms()])
        # check size
        self.assertEqual(4579, atomsNumT)
        # check chain names
        d1, d2 = aSH2.getModelsChains()
        chains = d1[0].keys()
        self.assertTrue('A' in chains)
        self.assertTrue('AA' in chains)
        self.assertTrue('C' in chains)
        self.assertTrue('D' in chains)
        self.assertFalse('B' in chains)

    def testExtractAllChains(self):
        pdb1 = self._importStructurePDB('6vsb')  # A, B, C
        _dictOperations = ProtAtomStrucOperate.operationsDictInv
        args = {'pdbFileToBeRefined': pdb1,
                'Operation': _dictOperations['extractAllChains']
                }

        protAtomStrucExtractChain = self.newProtocol(ProtAtomStrucOperate, **args)
        self.launchProtocol(protAtomStrucExtractChain)
        aSH2 = AtomicStructHandler()
        outFileName = protAtomStrucExtractChain.outputPdb_chainC.getFileName()
        aSH2.read(outFileName)
        atomsNumT = len([atom.id for atom in aSH2.getStructure().get_atoms()])
        self.assertEqual(7327, atomsNumT)

class TestOperateOffline(TestImportBase):
    """Tests with a small synthetic structure (no network)"""

    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        cls.tmpDir = tempfile.mkdtemp(prefix='operate_test_')
        # chain A: residues 1..10, chain B: residues 1..5
        cls.pdb = cls._import(cls._createCif('two_chains.cif',
                                             {'A': 10, 'B': 5}))
        cls.pdbC = cls._import(cls._createCif('chain_c.cif', {'C': 3}))

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmpDir, ignore_errors=True)

    @classmethod
    def _createCif(cls, name, chains):
        structure = Structure('test')
        model = Model(0)
        structure.add(model)
        serial = 1
        for chainId, numResidues in chains.items():
            chain = Chain(chainId)
            model.add(chain)
            for i in range(1, numResidues + 1):
                residue = Residue((' ', i, ' '), 'ALA', '    ')
                chain.add(residue)
                residue.add(Atom('CA', np.array([i, serial, 0.]), 0., 1., ' ',
                                 ' CA ', serial, 'C'))
                serial += 1
        fileName = os.path.join(cls.tmpDir, name)
        io = MMCIFIO()
        io.set_structure(structure)
        io.save(fileName)
        return fileName

    @classmethod
    def _import(cls, fileName):
        args = {'inputPdbData': ProtImportPdb.IMPORT_FROM_FILES,
                'pdbId': fileName,
                'pdbFile': fileName,
                # just copy the file: no conversion with ChimeraX
                'skipChimera': True}
        prot = cls.newProtocol(ProtImportPdb, **args)
        cls.launchProtocol(prot)
        return prot.outputPdb

    def _protocol(self, operation, **kwargs):
        args = {'pdbFileToBeRefined': self.pdb,
                'Operation': ProtAtomStrucOperate.operationsDictInv[operation]}
        args.update(kwargs)
        return self.newProtocol(ProtAtomStrucOperate, **args)

    def _run(self, operation, **kwargs):
        prot = self._protocol(operation, **kwargs)
        self.launchProtocol(prot)
        return prot

    @staticmethod
    def _residues(atomStruct):
        """{chain id: [residue numbers]} of the first model"""
        structure = AtomicStructHandler(atomStruct.getFileName()).getStructure()
        return {chain.id: [res.id[1] for res in chain]
                for chain in structure[0]}

    # ------------------------------------------------------------------
    def testParseChain(self):
        parse = ProtAtomStrucOperate.parseChain
        self.assertEqual(parse('{"model": 1, "chain": "B", "residues": 5}'),
                         {'model': 1, 'chain': 'B'})
        self.assertEqual(parse('A'), {'model': 0, 'chain': 'A'})
        self.assertEqual(parse(' 1 '), {'model': 0, 'chain': '1'})
        with self.assertRaises(ValueError):
            parse('')
        with self.assertRaises(ValueError):
            parse(None)

    def testExtractChainPlainId(self):
        """the chain can be typed, it is not necessary to use the wizard"""
        prot = self._run('extractChain', inputStructureChain='A',
                         start=3, end=6)
        self.assertEqual(self._residues(prot.outputPdb), {'A': [3, 4, 5, 6]})

    def testExtractChainWholeChain(self):
        prot = self._run('extractChain', inputStructureChain='B',
                         start=-1, end=-1)
        self.assertEqual(self._residues(prot.outputPdb),
                         {'B': [1, 2, 3, 4, 5]})

    def testRenumberChain(self):
        prot = self._run('reNumberChain', inputStructureChain='B', offset=10)
        residues = self._residues(prot.outputPdb)
        self.assertEqual(residues['B'], [11, 12, 13, 14, 15])
        self.assertEqual(residues['A'], list(range(1, 11)))

    def testRenameChain(self):
        prot = self._run('reNameChain', inputStructureChain='B',
                         chainName='Z')
        residues = self._residues(prot.outputPdb)
        self.assertEqual(sorted(residues), ['A', 'Z'])
        self.assertEqual(residues['Z'], [1, 2, 3, 4, 5])

    def testExtractAllChains(self):
        prot = self._run('extractAllChains')
        self.assertEqual(self._residues(prot.outputPdb_chainA),
                         {'A': list(range(1, 11))})
        self.assertEqual(self._residues(prot.outputPdb_chainB),
                         {'B': [1, 2, 3, 4, 5]})

    def testAddChain(self):
        prot = self._run('addChain', InputAtomStruct2=[self.pdbC])
        residues = self._residues(prot.outputPdb)
        self.assertEqual(sorted(residues), ['A', 'B', 'C'])
        self.assertEqual(residues['C'], [1, 2, 3])

    def testChimeraScript(self):
        """one 'open' for each output and the script is rewritten from
        scratch each time (it is not duplicated if a step is repeated)"""
        prot = self._run('extractAllChains')
        fileName = prot._getExtraPath('chimera_output.cxc')

        def opens():
            with open(fileName) as f:
                return [line for line in f if line.startswith('open')]

        # axis + two atomic structures
        self.assertEqual(len(opens()), 3)
        prot._writeChimeraScript()
        self.assertEqual(len(opens()), 3)

    # ------------------------------------------------------------------
    def testValidate(self):
        self.assertEqual(self._protocol(
            'extractChain', inputStructureChain='A')._validate(), [])
        self.assertTrue(self._protocol(
            'extractChain', pdbFileToBeRefined=None)._validate(),
            "null input not detected")
        self.assertTrue(self._protocol(
            'extractChain', inputStructureChain='')._validate(),
            "empty chain not detected")
        errors = self._protocol(
            'extractChain', inputStructureChain='X')._validate()
        self.assertTrue(errors, "chain that does not exist not detected")
        self.assertIn('A, B', errors[0])  # shows the available chains
        self.assertTrue(self._protocol(
            'extractChain', inputStructureChain='A',
            start=8, end=3)._validate(), "start > end not detected")
        self.assertTrue(self._protocol(
            'reNameChain', inputStructureChain='A',
            chainName='')._validate(), "empty chain name not detected")
        self.assertTrue(self._protocol('addChain')._validate(),
                        "addChain without structures not detected")
        self.assertEqual(self._protocol(
            'addChain', InputAtomStruct2=[self.pdbC])._validate(), [])
