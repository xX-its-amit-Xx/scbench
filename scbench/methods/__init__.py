# SPDX-License-Identifier: GPL-3.0-or-later
"""Built-in integration methods for scBench.

The submodules here register methods into :data:`scbench.registry.METHODS` via
the ``@register_method`` decorator. They are imported explicitly by
:func:`scbench.registry.load_plugins`; we deliberately do **not** import them at
package-import time so that ``import scbench`` does not pull heavy backends
(scanpy, scvi-tools, harmonypy, bbknn, rpy2).

- ``python_methods`` -- the Scanpy-stack methods (unintegrated, harmony, bbknn, scvi)
- ``r_methods``      -- the Seurat-stack methods, dispatched over the R subprocess bridge
"""
