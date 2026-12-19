# SPDX-FileCopyrightText: 2023-present Matt Loose <matt.loose@nottingham.ac.uk>
#
# SPDX-License-Identifier: MIT

"""Model-file location.

``models.DIR`` is outside the ROBIN package, under ``ROBIN_RESOURCES_DIR/models``
(default ``~/.robin/resources/models``). It is resolved on each access so a
change to ``ROBIN_RESOURCES_DIR`` is picked up without re-importing.
"""


def __getattr__(name: str):
    if name == "DIR":
        from robin.utils.external_resources import get_models_dir

        return get_models_dir()
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
