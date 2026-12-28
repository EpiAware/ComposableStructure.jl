# Standard EpiAware docstring conventions. DocStringExtensions `@template`
# blocks give every function, type, and the module a consistent docstring
# layout: a header and the authored prose. The only type is `Strata`, whose
# fields are internal, so they are not listed.
#
# PACKAGE-OWNED: scaffold writes this once and never overwrites it.

@template (FUNCTIONS, METHODS, MACROS) = """
$(TYPEDSIGNATURES)
$(DOCSTRING)
"""

@template TYPES = """
$(TYPEDEF)
$(DOCSTRING)
"""

@template MODULES = """
$(DOCSTRING)

---
## Exports
$(EXPORTS)
---
## Imports
$(IMPORTS)
"""
