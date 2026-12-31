Installation Instructions
=========================

DYCOVE is compatible with Python 3.10-3.13 (see Issues or notes below for some current incompatibilities). 
There are three general dependencies, which are `numpy <https://numpy.org/install/>`_, `xarray <https://pypi.org/project/xarray/>`_, `scipy <https://www.scipy.org/install.html>`_, and `matplotlib <https://matplotlib.org/>`_.
However, there are additional dependencies depending on the underlying numerical model to be used, and if the :class:`~dycove.utils.plotting.ModelPlotter` will be used.

Regardless of how DYCOVE will be used, start by creating a new environment of some sort:

.. code-block:: python

   conda create -n dycove_env python=3.13


Install ANUGA
-------------

For DYCOVE with ANUGA, `anuga <https://github.com/GeoscienceAustralia/anuga_core>`_ [1]_ must be installed.
ANUGA may have additional dependencies depending on the application, such as `mpi4py <https://pypi.org/project/mpi4py/>`_ for running in parallel.
The easiest way to install ANUGA is to create a new ``conda`` environment and install via ``conda-forge`` (from the `ANUGA documentation page <https://anuga.readthedocs.io/en/latest/installation/install_anuga.html>`_):

.. code-block:: python

   conda install -c conda-forge anuga mpi4py


Install Delft3D FM
------------------

For DYCOVE with Delft3D FM, the `software itself <https://oss.deltares.nl/web/delft3dfm>`_ [2]_ will of course need to be licensed and installed locally.
DYCOVE has been tested with Delft3D FM Suite 2021, 2024, 2026 versions, although 2026 has not been tested on linux.
From a Python standpoint, it is recommended to create a new environment to install DYCOVE and its dependency `bmi-python <https://github.com/openearth/bmi-python>`_, which provides a Basic Model Interface [3]_ between Python and the Delft3D FM software.
From a dedicated environment, the easiest way to install ``bmi-python`` is from source:

.. code-block:: python

   git clone https://github.com/openearth/bmi-python.git
   cd bmi-python
   pip install -e .

Windows users may also need to install `pypiwin32 <https://pypi.org/project/pypiwin32/>`_:

.. code-block:: python

   pip install pypiwin32

**Update**: The DYCOVE implementation of the DFM ``bmi`` library is not currently working with Python 3.11 and 3.12.

For parallel DYCOVE-DFM runs, `mpi4py <https://pypi.org/project/mpi4py/>`_ must also be installed, together with an MPI-enabled Delft3D FM installation.


Install Plotting Libraries
--------------------------

DYCOVE's :class:`~dycove.utils.plotting.ModelPlotter` is a convenient way to plot outputs.
The additional dependencies are `tqdm <https://pypi.org/project/tqdm/>`_ and `imageio <https://pypi.org/project/ImageIO/>`_.


Installing DYCOVE
-----------------

DYCOVE itself can be installed from source like any other package:

.. code-block:: python

   git clone https://github.com/Ecomomo-lab/dycove-model.git
   cd dycove-model
   pip install -e .

To install with the :class:`~dycove.utils.plotting.ModelPlotter` dependencies:

.. code-block:: python

   pip install -e .[plot]


Testing DYCOVE
--------------

DYCOVE includes a suite of unit and integration tests.
A typical user may have no need to run these tests, but anyone who plans to make changes to the code should do so.
Tests can be run by navigating to the ``tests`` folder and running the following from your dedicated DFM or ANUGA environment:

.. code-block:: bash

   python run_tests.py anuga

DFM users would swap out ``anuga`` for ``dfm``.

The unit tests are model agnostic, but the integration tests depend on a working installation of one of the two backends.
The integration tests use a simple 2 x 8 cell domain with stepped elevation and a simple enough boundary water level signal that allows us to anticipate exactly the colonization and mortality that should occur in each cell.
We also test the growth module, which is independent of hydrodynamics.
Lastly, in ``test_coupling.py`` we show that the vegetation arrays are being pushed to the backend model correctly and received back from the model as well.
We ensure that vegetation is imparting an additional drag force on the flow that is not present without vegetation.


References
----------

.. [1] Lesser, G. R., Roelvink, J. A., van Kester, J. A. T. M., and Stelling, G. S., 2004. Development and validation of a three-dimensional morphological model. Coastal engineering, 51(8-9), 883–915. https://doi.org/10.1016/j.coastaleng.2004.07.014

.. [2] Davies, G., and Roberts, S., 2015. Open source flood simulation with a 2D discontinuous-elevation hydrodynamic model. In Proceedings of MODSIM 2015. https://doi.org/10.1016/j.coastaleng.2011.03.010

.. [3] Hutton, E. W. H., Piper, M. D., and Tucker, G. E., 2020. The Basic Model Interface 2.0: A standard interface for coupling numerical models in the geosciences. Journal of Open Source Software, 5(51), 2317. https://doi.org/10.21105/joss.02317.
