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

"""Tests of the viewers. Chimera is not started: we check the registration
of the viewers and the script that they write."""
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

from pwem.constants import SYM_CYCLIC
from pwem.protocols.protocol_import import ProtImportPdb
from pyworkflow.plugin import Domain
from pyworkflow.tests import BaseTest, setupTestProject

from atomstructutils.protocols import (ProtAtomStrucConvertSymmetry,
                                       ProtAtomStrucOperate,
                                       ProtAverageSubunits,
                                       ProtAtomStructApplySymmetry)
from atomstructutils.protocols.protocol_apply_sym import SUPPORTED_SYMMETRIES
from atomstructutils.viewers.viewer import (ProtAtomStrucSymmetryViewer,
                                            writeSymmetryChimeraScript)


class TestViewers(BaseTest):

    @classmethod
    def setUpClass(cls):
        setupTestProject(cls)
        cls.tmpDir = tempfile.mkdtemp(prefix='viewers_test_')
        structure = Structure('test')
        model = Model(0)
        structure.add(model)
        chain = Chain('A')
        model.add(chain)
        for i in range(1, 4):
            residue = Residue((' ', i, ' '), 'ALA', '    ')
            chain.add(residue)
            residue.add(Atom('CA', np.array([i * 3., 10., 0.]), 0., 1., ' ',
                             ' CA ', i, 'C'))
        fileName = os.path.join(cls.tmpDir, 'small.cif')
        io = MMCIFIO()
        io.set_structure(structure)
        io.save(fileName)
        args = {'inputPdbData': ProtImportPdb.IMPORT_FROM_FILES,
                'pdbId': fileName, 'pdbFile': fileName,
                'skipChimera': True}
        prot = cls.newProtocol(ProtImportPdb, **args)
        cls.launchProtocol(prot)
        cls.pdb = prot.outputPdb

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmpDir, ignore_errors=True)

    def testOneViewerPerProtocol(self):
        """Viewers are registered by class name: two classes with the same
        name overwrite each other. Each protocol must have one viewer."""
        viewers = Domain.getViewers()
        for protocol in (ProtAtomStrucConvertSymmetry,
                         ProtAtomStructApplySymmetry,
                         ProtAtomStrucOperate, ProtAverageSubunits):
            found = [name for name, viewer in viewers.items()
                     if protocol in getattr(viewer, '_targets', [])]
            self.assertEqual(len(found), 1,
                             "%s viewers for %s: %s" %
                             (len(found), protocol.__name__, found))
        self.assertIn('ProtAtomStrucSymmetryViewer', viewers)
        self.assertNotIn('ProtAtomStrucConvertSymmetryViewer', viewers)

    def _checkScript(self, prot):
        fnCmd = prot._getExtraPath('chimera_output.cxc')
        writeSymmetryChimeraScript(prot, fnCmd)
        with open(fnCmd) as f:
            lines = f.read().splitlines()
        opens = [l for l in lines if l.startswith('open')]
        self.assertTrue(opens[0].endswith('axis_output.bild'))
        # input and output atomic structures
        self.assertEqual(len(opens), 3, lines)
        self.assertEqual(opens[1], 'open %s' % os.path.abspath(
            self.pdb.getFileName()))
        output = [o for _, o in prot.iterOutputAttributes()][0]
        self.assertEqual(opens[2], 'open %s' % os.path.abspath(
            output.getFileName()))
        self.assertEqual(lines[-1], 'view')
        # writing it again gives the same script
        writeSymmetryChimeraScript(prot, fnCmd)
        with open(fnCmd) as f:
            self.assertEqual(f.read().splitlines(), lines)

    def testApplySymScript(self):
        prot = self.newProtocol(ProtAtomStructApplySymmetry,
                                pdbFileToBeRefined=self.pdb,
                                symmetryGroup=SUPPORTED_SYMMETRIES.index(
                                    SYM_CYCLIC),
                                symmetryOrder=3)
        self.launchProtocol(prot)
        self._checkScript(prot)

    def testConvertSymScript(self):
        prot = self.newProtocol(ProtAtomStrucConvertSymmetry,
                                pdbFileToBeRefined=self.pdb,
                                originSymmetryGroup=1,
                                targetSymmetryGroup=0)
        self.launchProtocol(prot)
        self._checkScript(prot)

    def testViewerReturnsChimeraView(self):
        """the viewer returns a view that launches chimera with the script
        (it is not shown here)"""
        from pwem.viewers import ChimeraView
        prot = self.newProtocol(ProtAtomStructApplySymmetry,
                                pdbFileToBeRefined=self.pdb,
                                symmetryOrder=2)
        self.launchProtocol(prot)
        viewer = ProtAtomStrucSymmetryViewer(project=self.proj,
                                             protocol=prot)
        views = viewer._visualize(prot)
        self.assertEqual(len(views), 1)
        self.assertIsInstance(views[0], ChimeraView)
        self.assertIn('chimera_output.cxc', views[0]._cmd)
