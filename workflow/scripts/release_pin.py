"""Release pins (``rfam_pin_release``, ``jaspar_pin_release``) and the checks
behind an unpinned release.

A pin is on when absent or null; otherwise a boolean, one of
true/false/yes/no/on/off/1/0 as text, or the number 1 or 0 (an unquoted
``on``/``off`` is a boolean to PyYAML, a quoted one text; ``1.0`` is the
number 1, as js-yaml reads it). Anything else is an error. The builder's
``releasePinFromConfig`` takes the same values.

:func:`url_exists` asks a server whether it has a file, retrying a server
that can't be asked (EBI's HTTPS server refuses connections in bursts).

Stdlib only: imported by ``rfam_release.py`` and ``jaspar.py``.
"""

import time
import urllib.error
import urllib.request

_TRUE = ("true", "yes", "on", "1")
_FALSE = ("false", "no", "off", "0")

# A server that can't be asked gets TRIES tries, RETRY_DELAY seconds apart,
# each with the caller's timeout; read when called, so tests can lower them.
TRIES = 3
RETRY_DELAY = 5


def pin_setting(config, key):
    """``config[key]`` as a bool (default true); ValueError for any other value."""
    pin = config.get(key, True)
    if pin is None:
        return True
    if isinstance(pin, bool):
        return pin
    if isinstance(pin, (int, float)) and pin in (0, 1):
        return pin == 1
    if isinstance(pin, str) and pin.strip().lower() in _TRUE + _FALSE:
        return pin.strip().lower() in _TRUE
    raise ValueError(f"{key} must be true or false; got {pin!r}")


def _transient(error):
    """True for an error worth another try: no answer, or a server error (5xx)."""
    if isinstance(error, urllib.error.HTTPError):
        return error.code >= 500
    return isinstance(error, OSError)


def retried(call, tries=None, delay=None, sleep=None):
    """call(), tried again while it fails without an answer (or with a 5xx)."""
    tries = TRIES if tries is None else tries
    delay = RETRY_DELAY if delay is None else delay
    sleep = sleep or time.sleep
    for attempt in range(tries):
        try:
            return call()
        except Exception as e:
            if not _transient(e) or attempt == tries - 1:
                raise
            sleep(delay)


def url_exists(url, timeout=10):
    """True if the server has ``url``; False if it answers that it hasn't (a
    4xx such as 404); raises when it can't be asked (refused, dropped or
    garbled connections, or a 5xx, after the retries)."""
    def head():
        req = urllib.request.Request(url, method="HEAD", headers={"User-Agent": "epicc"})
        with urllib.request.urlopen(req, timeout=timeout) as r:
            return 200 <= r.status < 300
    try:
        return retried(head)
    except urllib.error.HTTPError as e:
        if e.code < 500:
            return False
        raise
