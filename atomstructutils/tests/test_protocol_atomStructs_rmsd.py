# ***************************************************************************
# * Authors: Daniel Del Hoyo (ddelhoyo@cnb.csic.es)
# *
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
# ***************************************************************************/

import os

from atomstructutils.protocols import ProtRMSDAtomStructs
from pyworkflow.tests import BaseTest, setupTestProject, DataSet
from pwem.protocols.protocol_import import ProtImportSetOfAtomStructs


class TestImportBase(BaseTest):
    @classmethod
    def setUpClass(cls):
      setupTestProject(cls)
      cls.ds = DataSet.getDataSet('model_building_tutorial')

    @classmethod
    def _importStructurePDBSet(cls):
        args = {'inputPdbData': ProtImportSetOfAtomStructs.IMPORT_FROM_FILES,
                'filesPath': cls.ds.getFile('PDBx_mmCIF'),
                'filesPattern': cls.ds.getFile('PDBx_mmCIF/1ake_*.pdb')
                }
        protImportPDBs = cls.newProtocol(ProtImportSetOfAtomStructs, **args)
        protImportPDBs.setObjLabel('import 1akes structures\n')
        cls.launchProtocol(protImportPDBs)

        return getattr(protImportPDBs, protImportPDBs._OUTNAME)

class TestRMSD(TestImportBase):

    def testRMSD(self):
        """"""
        inputASs = self._importStructurePDBSet()
        args = {'inputStructureSet': inputASs,
                'chains': '',
                'considerAtoms': 2,
                }

        protRMSDAll = self.newProtocol(ProtRMSDAtomStructs, **args)
        protRMSDAll.setObjLabel('RMSD for all atoms')
        self.launchProtocol(protRMSDAll)

        # three structures -> three pairs; this value was obtained with the
        # first version of the protocol (1ake_start, 1ake_mut1, 1ake_mut2)
        outSet = protRMSDAll.outputAtomStructs
        self.assertEqual(outSet.getSize(), 3)
        self.assertAlmostEqual(float(outSet.overallRMSD), 2.3266, places=3)
        # the summary is read from the output (not from the memory)
        reloaded = self.proj.getProtocol(protRMSDAll.getObjId())
        self.assertIn('2.3266', ' '.join(reloaded._summary()))
        # every pair has its own result file
        for index in range(3):
            self.assertTrue(os.path.exists(
                protRMSDAll._getExtraPath('rmsd_pair_%04d.json' % index)))
        # the per-residue RMSD is saved in the output atomic structures
        for atomStruct in outSet:
            with open(atomStruct.getFileName()) as cif:
                self.assertIn(ProtRMSDAtomStructs._ATTRNAME, cif.read())

    def testValidateNeedsTwoStructures(self):
        inputASs = self._importStructurePDBSet()
        args = {'inputStructureSet': inputASs}
        prot = self.newProtocol(ProtRMSDAtomStructs, **args)
        self.assertEqual(prot._validate(), [])
        # a set with a single structure
        from pwem.objects import SetOfAtomStructs
        small = SetOfAtomStructs.create(self.getOutputPath())
        small.append(inputASs.getFirstItem().clone())
        prot2 = self.newProtocol(ProtRMSDAtomStructs,
                                 inputStructureSet=small)
        self.assertTrue(prot2._validate(), "a single structure is not enough")
