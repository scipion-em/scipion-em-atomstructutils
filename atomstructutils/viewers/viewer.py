# **************************************************************************
# *
# * Authors:  Roberto Marabini (roberto@cnb.csic.es), May 2013
# *           Marta Martinez (mmmtnez@cnb.csic.es)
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
import os

from pwem.objects import AtomStruct
from pwem.viewers import Chimera, ChimeraView
from pyworkflow.viewer import DESKTOP_TKINTER, Viewer, MessageView, MSG_ERROR

from atomstructutils.protocols import (ProtAtomStrucOperate,
                                       ProtAverageSubunits,
                                       ProtAtomStrucConvertSymmetry,
                                       ProtAtomStructApplySymmetry)


class ProtAtomStrucOperateViewer(Viewer):
    """ Visualize the output of the protocols operate and average_sub_unit
    with Chimera, using the script created by the protocol """
    _environments = [DESKTOP_TKINTER]
    _label = 'atomStruct Operate viewer'
    _targets = [ProtAtomStrucOperate, ProtAverageSubunits]

    def _visualize(self, obj, **args):
        fnCmd = self.protocol._getExtraPath("chimera_output.cxc")
        if not os.path.exists(fnCmd):
            return [MessageView("The protocol has not created any output "
                                "yet, there is nothing to show.",
                                title="Nothing to show", msgType=MSG_ERROR)]
        return [ChimeraView(fnCmd)]


def writeSymmetryChimeraScript(protocol, fnCmd):
    """Create a Chimera script that shows the input atomic structure of
    'protocol' and all its atomic structure outputs"""
    inputAtomStruct = protocol.pdbFileToBeRefined.get()
    bildFileName = os.path.abspath(protocol._getExtraPath("axis_output.bild"))
    Chimera.createCoordinateAxisFile(150.,
                                     bildFileName=bildFileName,
                                     sampling=1.)
    with open(fnCmd, 'w') as f:
        f.write("open %s\n" % bildFileName)
        f.write("cofr 0,0,0\n")  # set center of coordinates
        f.write("open %s\n" % os.path.abspath(inputAtomStruct.getFileName()))
        f.write("style stick\n")
        for _, output in protocol.iterOutputAttributes(AtomStruct):
            f.write("open %s\n" % os.path.abspath(output.getFileName()))
        f.write("view\n")


class ProtAtomStrucSymmetryViewer(Viewer):
    """ Show, with Chimera, the input atomic structure and the one created
    by the protocols convert_sym and apply_sym """
    _environments = [DESKTOP_TKINTER]
    _label = 'symmetry viewer'
    _targets = [ProtAtomStrucConvertSymmetry, ProtAtomStructApplySymmetry]

    def _visualize(self, obj, **args):
        fnCmd = self.protocol._getExtraPath("chimera_output.cxc")
        writeSymmetryChimeraScript(self.protocol, fnCmd)
        return [ChimeraView(fnCmd)]
