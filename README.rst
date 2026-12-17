==========================================
Scipion plugin: scipion-em-atomstructutils
==========================================

Utilities for handling PDB/mmCIF atomic structure files.

Current plugin protocols:

* **operate**: operations on atomic structures. The available operations are:

  * *addChain*: perform the union of several atomic structures.
  * *extractChain*: extract a chain (or a range of residues of a chain).
  * *reNumberChain*: renumber the residues of a chain by adding an offset.
  * *reNameChain*: give a new name to a chain.
  * *extractAllChains*: extract every chain into a separate atomic structure.

* **convert_sym**: takes an atomic structure in any icosahedral symmetry and rotates it to another.
* **apply_sym**: applies a symmetry (cyclic, dihedral, tetrahedral, octahedral, icosahedral or
  helical) to an atomic structure and creates a new structure with the symmetry-related copies.
  The symmetry axes must go through the origin of coordinates.
* **average_sub_unit**: averages the density of the subunits of a volume that are related by
  the given atomic structures (for example hexons in a unit cell).
* **RMSD atomic structures**: computes the RMSD between all pairs of atomic structures in a set,
  overall and per residue.

===================
Install this plugin
===================

You will need to use `3.0.0 <https://scipion-em.github.io/docs/release-3.0.0/docs/scipion-modes/how-to-install.html>`_ version of Scipion to run these protocols.

- **Stable version**

.. code-block::

      scipion installp -p scipion-em-atomstructutils

OR

  - through the plugin manager GUI by launching Scipion and following **Configuration** >> **Plugins**

- **Developer's version**

1. Download repository:

.. code-block::

            git clone https://github.com/scipion-em/scipion-em-atomstructutils.git

2. Install:

.. code-block::

            scipion installp -p path_to_scipion-em-atomstructutils --devel

- **Binary files**

This plugin is a pure Python module. It does not need any external binary.

- **Tests**

To check the installation, simply run the following Scipion tests:
    * `scipion test --grep TestOperate --run`
    * `scipion test --grep TestConvertSymmetry --run`
    * `scipion test --grep TestAverageSubUnit --run`
    * `scipion test --grep TestRMSD --run`

========
Examples
========

See `Model Building Tutorial <https://github.com/I2PC/scipion/wiki/tutorials/tutorial_model_building_basic.pdf>`_


===============
Buildbot status
===============

Status devel version:

.. image:: http://scipion-test.cnb.csic.es:9980/badges/atomstructutils_devel.svg

Status production version:

.. image:: http://scipion-test.cnb.csic.es:9980/badges/atomstructutils_prod.svg
