"""Exceptions shared by the request, cache and service code."""

from typing import Optional


class TransientServiceError(Exception):
    """A service could not answer now; the query may succeed later.

    Raised inside ``query_molecule_cache``, it is swallowed and nothing is
    saved, so the query is repeated next time instead of being cached as
    "not found".
    """


class ServiceRequestError(TransientServiceError):
    """An HTTP request failed after all retries.

    Raised by ``_resilient_request`` for timeouts and unexpected status codes
    (e.g. 500 or 503). A legitimate "not found", i.e. one of the request's
    ``rejected_status_codes`` such as 404, is returned as ``None`` instead.

    Attributes:
        url (Optional[str]): The URL requested.
        status_code (Optional[int]): The last status code received, if any.
    """

    def __init__(
        self, message: str, url: Optional[str] = None, status_code: Optional[int] = None
    ):
        super().__init__(message)
        self.url = url
        self.status_code = status_code
