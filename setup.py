"""A setuptools based setup module.

See:
https://packaging.python.org/en/latest/distributing.html
https://github.com/pypa/sampleproject
"""

# Always prefer setuptools over distutils
from setuptools import setup, find_packages
# To use a consistent encoding
from codecs import open
from os import path
import re

here = path.abspath(path.dirname(__file__))

# Read the version without importing the package: importing it requires
# Scipion (pwem), which is not available in an isolated build environment.
with open(path.join(here, 'atomstructutils', '__init__.py'),
          encoding='utf-8') as f:
    __version__ = re.search(r'^__version__\s*=\s*[\'"]([^\'"]+)[\'"]',
                            f.read(), re.M).group(1)

# Get the long description from the README file
with open(path.join(here, 'README.rst'), encoding='utf-8') as f:
    long_description = f.read()

with open('requirements.txt') as f:
    requirements = f.read().splitlines()

setup(
    name='scipion-em-atomstructutils',
    version=__version__,
    description='A Scipion plugin to manipulate atomic structure files (PDB/MMCIF)',
    long_description=long_description,
    url='https://github.com/scipion-em/scipion-em-atomstructutils',
    author='Roberto Marabini and Marta Martinez',
    author_email='scipion@cnb.csic.es',
    license='AGPL-3.0-or-later',
    classifiers=[
        'Development Status :: 5 - Production/Stable',
        'Intended Audience :: Science/Research',
        'Topic :: Scientific/Engineering :: Bio-Informatics',
        'License :: OSI Approved :: GNU Affero General Public License v3 or later (AGPLv3+)',
        'Programming Language :: Python :: 3',
        'Programming Language :: Python :: 3 :: Only',
    ],
    keywords='scipion pdb mmcif atomic-structure scipion-3',
    python_requires='>=3.8',
    packages=find_packages(),
    install_requires=requirements,  # requirements is already a list
    include_package_data=True,
    package_data={
       'atomstructutils': ['tool.png'],
    },
    entry_points={
        'pyworkflow.plugin': 'atomstructutils = atomstructutils'
    }
)
