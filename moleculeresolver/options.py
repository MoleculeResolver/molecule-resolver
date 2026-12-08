"""Option types and shared state used across the resolver modules."""

from contextvars import ContextVar
from typing import Literal, Optional

SearchStrategy = Literal["first_hit", "exhaustive", "all_matches"]

_SEARCH_STRATEGIES = ("first_hit", "exhaustive", "all_matches")

# When set, filter_and_combine_molecules() also records every molecule that
# passed the filters, before they are reduced to a single one. This is how the
# "all_matches" strategy sees all matches of a provider without every provider
# method having to return them. A ContextVar keeps threads independent.
_MATCH_COLLECTOR: ContextVar[Optional[list]] = ContextVar(
    "moleculeresolver_match_collector", default=None
)

# "legacy" is deprecated: it is an alias of "consensus"
ResolutionMode = Literal["consensus", "strict_isomer", "legacy"]
