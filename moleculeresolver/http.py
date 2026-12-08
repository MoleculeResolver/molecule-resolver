"""HTTP session handling and resilient requests."""

import requests

from moleculeresolver.errors import ServiceRequestError
import time
from typing import Any, Optional, Union
import ssl
import urllib3


class CustomHttpAdapter(requests.adapters.HTTPAdapter):
    """
    A custom HTTP adapter that allows for specifying an SSL context.

    This class is a workaround for the SSL error described in
    https://stackoverflow.com/questions/71603314/ssl-error-unsafe-legacy-renegotiation-disabled/71646353#71646353

    It extends the HTTPAdapter class from the requests library, allowing the use of a custom SSL context
    when making HTTP requests.

    Attributes:
        ssl_context (Optional[ssl.SSLContext]): The SSL context to use for HTTPS connections.
    """

    def __init__(self, ssl_context: Optional[ssl.SSLContext] = None, **kwargs) -> None:
        """
        Initialize the CustomHttpAdapter.

        Args:
            ssl_context (Optional[ssl.SSLContext]): The SSL context to use. Defaults to None.

            **kwargs: Additional keyword arguments to pass to the parent HTTPAdapter.

        Returns:
            None
        """
        self.ssl_context = ssl_context
        super().__init__(**kwargs)

    def init_poolmanager(
        self, connections: int, maxsize: int, block: bool = False
    ) -> None:
        """
        Initialize the connection pool manager with the custom SSL context.

        This method overrides the parent class method to use the custom SSL context
        when initializing the pool manager.

        Args:
            connections (int): The number of connection pools to cache.

            maxsize (int): The maximum number of connections to save in the pool.

            block (bool): Whether the connection pool should block for connections. Defaults to False.

        Returns:
            None
        """
        self.poolmanager = urllib3.poolmanager.PoolManager(
            num_pools=connections,
            maxsize=maxsize,
            block=block,
            ssl_context=self.ssl_context,
        )


class HttpMixin:
    """Mixin for MoleculeResolver: hTTP session handling and resilient requests."""

    def _init_session(
        self, pool_connections: Optional[int] = None, pool_maxsize: Optional[int] = None
    ) -> None:
        """
        Initialize HTTP sessions for making requests.

        Sets up two sessions: a general session and a specific session for CompTox.
        Configures connection pooling and SSL contexts for these sessions.

        Args:
            pool_connections (Optional[int]): The number of connection pools to cache.
            If None, it's set to twice the number of available services.

            pool_maxsize (Optional[int]): The maximum number of connections to save in the pool.
            If None, it's set to 10. The minimum value is always 10.

        Notes:
            - This method is idempotent; it will not reinitialize existing sessions.
            - The CompTox session uses a custom SSL context to handle specific SSL requirements.
        """
        if self._session is not None:
            return

        if pool_connections is None:
            # reserve two connections for each service in case of different hosts are used.
            pool_connections = len(self._available_services) * 2

        if pool_maxsize is None:
            # default from documentation
            pool_maxsize = 10
        else:
            pool_maxsize = max(pool_maxsize, 10)

        self._session = requests.Session()
        self._session.mount(
            "https://",
            requests.adapters.HTTPAdapter(
                pool_connections=pool_connections,
                pool_maxsize=pool_maxsize,
                max_retries=2,
            ),
        )

        self._session_CompTox = requests.Session()
        ctx = ssl.create_default_context(ssl.Purpose.SERVER_AUTH)
        ctx.options |= 0x4
        self._session_CompTox.mount(
            "https://",
            CustomHttpAdapter(
                ctx,
                pool_connections=pool_connections,
                pool_maxsize=pool_maxsize,
                max_retries=2,
            ),
        )


    @staticmethod
    def _redact_request_kwargs(kwargs: Optional[dict[str, Any]]) -> Optional[dict[str, Any]]:
        """
        Return a copy of request kwargs with API keys and tokens in the headers masked.

        Args:
            kwargs (Optional[dict[str, Any]]): Keyword arguments passed to the request.

        Returns:
            Optional[dict[str, Any]]: The kwargs, safe to print or log.
        """
        if not kwargs or "headers" not in kwargs:
            return kwargs

        secret_headers = {"x-api-key", "authorization"}
        redacted_kwargs = dict(kwargs)
        redacted_kwargs["headers"] = {
            name: "***" if name.lower() in secret_headers else value
            for name, value in kwargs["headers"].items()
        }
        return redacted_kwargs


    def _resilient_request(
        self,
        url: str,
        kwargs: Optional[dict[str, Any]] = None,
        request_type: Optional[str] = "get",
        accepted_status_codes: list[int] = [200],
        rejected_status_codes: list[int] = [404],
        offline_status_codes: list[int] = [],
        max_retries: Optional[int] = 10,
        sleep_time: Union[int, float] = 2,
        allow_redirects: Optional[bool] = False,
        json: Optional[str] = None,
        return_response: Optional[bool] = False,
    ) -> Optional[str]:
        """
        Make a resilient HTTP request with retry logic.

        Attempts to make an HTTP request, handling various error conditions and retrying the request if necessary.

        Args:
            url (str): The URL to send the request to.

            kwargs (Optional[dict[str, Any]]): Additional keyword arguments for the request.

            request_type (Optional[str]): The type of HTTP request ('get' or 'post'). Defaults to 'get'.

            accepted_status_codes (list[int]): List of HTTP status codes to accept. Defaults to [200].

            rejected_status_codes (list[int]): List of HTTP status codes to reject. Defaults to [404].

            max_retries (Optional[int]): Maximum number of retry attempts. Defaults to 10.

            sleep_time (Union[int, float]): Time to sleep between retries in seconds. Defaults to 2.

            allow_redirects (Optional[bool]): Whether to allow URL redirection. Defaults to False.

            json (Optional[str]): JSON data to send in the request body. Defaults to None.

            return_response (Optional[bool]): If True, return the full response object instead of the text. Defaults to False.

        Returns:
            Optional[str]: The response text (or the response, see return_response) for an
            accepted status code, or None for a rejected one, i.e. a legitimate "not found".

        Raises:
            ValueError: If an invalid request_type is provided.
            requests.exceptions.ConnectionError: If connection errors persist after maximum
                retries, or the last status code is one of offline_status_codes.
            ServiceRequestError: If the request still fails after the retries (timeouts or
                status codes that are neither accepted nor rejected).

        Notes:
            - Automatically sets a user agent if not provided in the headers.
            - Uses different sessions for CompTox and other services.
            - Implements exponential backoff for retries.
        """
        # copied, as the timeout and user-agent are added below
        kwargs = dict(kwargs) if kwargs else {}

        if request_type not in ["get", "post"]:
            raise ValueError("The request_type must be either 'get' or 'post'.")

        if "timeout" not in kwargs:
            kwargs["timeout"] = 5

        headers = {}
        user_agent_is_set = False
        if "headers" in kwargs:
            headers = dict(kwargs["headers"])
            user_agent_is_set = "user-agent" in [key.lower() for key in headers.keys()]

        if user_agent_is_set is False:
            from moleculeresolver import __version__

            headers["user-agent"] = (
                f"MoleculeResolver/{__version__} (+https://github.com/MoleculeResolver/molecule-resolver)"
            )

        kwargs["headers"] = headers

        session = (
            self._session if "comptox" not in url.lower() else self._session_CompTox
        )
        n_try = 0
        while True:
            n_try += 1
            try:
                response = None

                if request_type == "get":
                    response = session.get(
                        url, **kwargs, json=json, allow_redirects=allow_redirects
                    )
                if request_type == "post":
                    response = session.post(
                        url, **kwargs, json=json, allow_redirects=allow_redirects
                    )

                if response.status_code in accepted_status_codes:
                    if return_response:
                        return response
                    # response_text = response.content.decode("utf8", errors="ignore")
                    # response_text = response_text.replace("\u200b", "")
                    # # find encoding errors
                    # if response_text != response.text:
                    #     if response_text.count(r"\u") + response_text.count(r"\x") > 0:
                    #         raise UnicodeEncodeError(
                    #             "Wrong character encoding was used."
                    #         )
                    return response.text
                elif response.status_code in rejected_status_codes:
                    return None
                else:
                    raise requests.exceptions.HTTPError("Wrong status_code.")

            except requests.exceptions.RequestException as error:
                time.sleep(sleep_time)

                if n_try > max_retries:
                    if isinstance(error, requests.exceptions.ConnectionError):
                        raise error

                    if (
                        response is not None
                        and response.status_code in offline_status_codes
                    ):
                        raise requests.exceptions.ConnectionError(
                            "The service is probably offline."
                        )

                    # a failed request is an error, not a "not found"
                    printable_kwargs = self._redact_request_kwargs(kwargs)
                    status_code = response.status_code if response is not None else None
                    if status_code is not None:
                        reason = f"HTTP status code: {status_code}"
                    else:
                        reason = f"{type(error).__name__}: {error}"
                    raise ServiceRequestError(
                        f"Request failed after {n_try} tries: {url} {printable_kwargs} ({reason})",
                        url=url,
                        status_code=status_code,
                    ) from error
