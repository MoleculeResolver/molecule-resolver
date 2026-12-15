"""Names, severities and deprecated aliases of ``Molecule.name_flags``.

Every flag is ``<topic>_<what happened>``; topics are ``isotope``, ``stereo``,
``ring`` and ``result`` (how the structure was obtained).

Severity:

- ``wrong``: the returned structure contradicts the name.
- ``check``: the name does not fix the answer, so the source or parser made a choice.
- ``info``: a fact about the name or the route taken; no problem implied.
"""

from __future__ import annotations

import warnings

FLAG_SEVERITY = {
    "isotope_label_missing": "wrong",
    "isotope_count_mismatch": "wrong",
    "isotope_label_unexpected": "wrong",
    "isotope_position_unverified": "check",
    "isotope_position_ambiguous": "check",
    "stereo_assumed_by_source": "check",
    "stereo_rotation_only": "check",
    "ring_form_unspecified": "check",
    "stereo_rotation_in_name": "info",
    "stereo_descriptor_ignored": "info",
    "result_built_from_parent": "info",
    "result_name_rewritten": "info",
}

# Names used up to 1.1.0. ``flag in molecule.name_flags`` still accepts them (with a
# DeprecationWarning) until 1.3.
DEPRECATED_FLAG_ALIASES = {
    "label_dropped": "isotope_label_missing",
    "label_count_mismatch": "isotope_count_mismatch",
    "label_unexpected": "isotope_label_unexpected",
    "label_position_unverified": "isotope_position_unverified",
    "label_position_ambiguous": "isotope_position_ambiguous",
    "stereo_from_convention": "stereo_assumed_by_source",
    "rotation_only_unresolved": "stereo_rotation_only",
    "optical_rotation_in_name": "stereo_rotation_in_name",
    "label_built": "result_built_from_parent",
    "name_rewritten": "result_name_rewritten",
}


def flag_severity(flag: str) -> str:
    """Return ``"wrong"``, ``"check"`` or ``"info"`` for a flag (old names accepted)."""
    return FLAG_SEVERITY[DEPRECATED_FLAG_ALIASES.get(flag, flag)]


class FlagList(list):
    """A list of flags whose membership test also accepts the deprecated names."""

    def __contains__(self, item):
        new = DEPRECATED_FLAG_ALIASES.get(item)
        if new is not None:
            warnings.warn(
                f"name flag {item!r} is deprecated; use {new!r}",
                DeprecationWarning,
                stacklevel=2,
            )
            item = new
        return super().__contains__(item)
