"""Send a file to a printer that runs Moonraker, as the Snapmaker U1 does. It uploads and never starts a print."""
import json
import re
import secrets
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

PORT = 7125
TIMEOUT_S = 60


def base_url(printer):
    """http://host:port from a host name, an IP address or a URL."""
    u = urllib.parse.urlsplit(printer if "://" in printer else f"http://{printer}")
    try:
        port = u.port
    except ValueError:
        port = -1
    if u.scheme not in ("http", "https") or not u.hostname or port == -1 or re.search(r"\s", u.hostname):
        raise ValueError(f"{printer!r} isn't a printer address. Use its IP address, such as 192.168.1.50.")
    host = f"[{u.hostname}]" if ":" in u.hostname else u.hostname
    return f"{u.scheme}://{host}:{port or (443 if u.scheme == 'https' else PORT)}"


def send(path, printer, api_key=None):
    """Upload G-code to the printer's file list; returns the name it has there."""
    url, path = base_url(printer), Path(path)
    mark = secrets.token_hex(16)
    name = path.name.replace('"', "_").replace("\r", "_").replace("\n", "_")
    body = (f'--{mark}\r\nContent-Disposition: form-data; name="root"\r\n\r\ngcodes\r\n'
            f'--{mark}\r\nContent-Disposition: form-data; name="file"; filename="{name}"\r\n'
            "Content-Type: application/octet-stream\r\n\r\n").encode() + path.read_bytes() + f"\r\n--{mark}--\r\n".encode()
    headers = {"Content-Type": f"multipart/form-data; boundary={mark}"}
    if api_key:
        headers["X-Api-Key"] = api_key
    try:
        with urllib.request.urlopen(urllib.request.Request(f"{url}/server/files/upload", body, headers), timeout=TIMEOUT_S) as r:
            reply = json.load(r)
    except urllib.error.HTTPError as e:
        hint = " It needs an API key: add --api-key." if e.code == 401 else ""
        raise ValueError(f"The printer at {url} refused the file ({e.code} {e.reason}).{hint}") from None
    except (urllib.error.URLError, TimeoutError, ConnectionError) as e:
        raise ValueError(f"No answer from {url} ({getattr(e, 'reason', e)}). Check the address and that the printer is on your network.") from None
    except ValueError:
        reply = None
    try:
        return reply["item"]["path"]
    except (KeyError, TypeError):
        raise ValueError(f"{url} answered, but not like a printer that runs Moonraker.") from None
