"""Supply MIT license metadata for both current and older setuptools."""

from setuptools import Distribution, setup

# The setuptools releases that support Python 3.8 predate SPDX metadata support.
if hasattr(Distribution().metadata, "license_expression"):
    setup(license_expression="MIT")
else:
    setup(license="MIT")
