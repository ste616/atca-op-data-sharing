#!/usr/bin/env python3
"""
BIGCAT Operational Data Sharing (ODS) subscriber service.

Subscribes to the ``ods_status_json`` ZMQ topic published by ``caobs_server``,
optionally merges ASKAP's ODS status, and atomically writes an NRAO-ODS-format
``ods.json`` file for satellite operators.
"""

from __future__ import annotations

import argparse
import ctypes
import ctypes.util
import datetime
import json
import logging
import os
import signal
import statistics
import sys
import tempfile
import time
from pathlib import Path
from typing import Any, Dict, List, Optional

ODS_TOPIC = b"ods_status_json"
PUB_PORT_OFFSET = 2
DEFAULT_OUTPUT = "/var/www/vhosts/www.narrabri.atnf.csiro.au/htdocs/ods/ods.json"
DEFAULT_ASKAP_ENDPOINT = "https://prod-api.vlbi.atnf.tools/get_status/askap"


def _string_to_degrees(t: str = "00:00:00", hours: bool = False) -> float:
    parts = t.strip().split(":")
    if len(parts) != 3:
        return 0.0
    sign = -1.0 if t.strip().startswith("-") else 1.0
    deg = abs(float(parts[0])) + float(parts[1]) / 60.0 + float(parts[2]) / 3600.0
    if hours:
        deg *= 15.0
    return deg * sign


class AskapOdsFetcher:
    """Optional ASKAP ODS status fetcher (mirrors legacy atca_ods_service.py)."""

    def __init__(self, endpoint: str = DEFAULT_ASKAP_ENDPOINT, timeout: float = 10.0):
        self.endpoint = endpoint
        self.timeout = timeout
        self._last_entry: Optional[Dict[str, Any]] = None

    def fetch(self) -> Optional[Dict[str, Any]]:
        try:
            import urllib.request

            with urllib.request.urlopen(self.endpoint, timeout=self.timeout) as resp:
                status = json.loads(resp.read().decode("utf-8"))
        except Exception as exc:
            logging.warning("ASKAP ODS fetch failed (%s); reusing cached entry", exc)
            return self._last_entry

        try:
            ant_state = status.get("state") or []
            good = [i for i, x in enumerate(ant_state) if x is not None]
            if not good:
                return self._last_entry
            ra_list = [_string_to_degrees(status["rightAscensionICRF"][i]) for i in good]
            dec_list = [_string_to_degrees(status["declinationICRF"][i]) for i in good]
            start_dt = datetime.datetime.fromisoformat(status["schedblock"]["startTime"])
            end_dt = start_dt + datetime.timedelta(seconds=status["schedblock"]["duration"])
            freqs = status["configuration"]["frequencies"]
            freq_low = min(f - 180.0 for f in freqs) * 1e6
            freq_high = max(f + 180.0 for f in freqs) * 1e6
            fmt = "%Y-%m-%dT%H:%M:%S.%f"
            self._last_entry = {
                "site_lat_deg": -26.697,
                "site_lon_deg": 116.631425,
                "site_el_m": 361.0,
                "site_id": "askap",
                "corr_integ_time_sec": 2.0,
                "src_id": status["schedblock"]["alias"],
                "src_ra_j2000_deg": statistics.mean(ra_list),
                "src_dec_j2000_deg": statistics.mean(dec_list),
                "src_is_pulsar_bool": False,
                "slew_sec": 0,
                "trk_rate_ra_deg_per_sec": 0,
                "trk_rate_dec_deg_per_sec": 0,
                "src_start_utc": start_dt.strftime(fmt),
                "src_end_utc": end_dt.strftime(fmt),
                "freq_lower_hz": freq_low,
                "freq_upper_hz": freq_high,
                "src_radius": 5,
                "notes": "current observation",
            }
        except Exception as exc:
            logging.warning("ASKAP ODS parse failed (%s); reusing cached entry", exc)
        return self._last_entry


def atomic_write_json(output_path: Path, payload: Dict[str, Any]) -> None:
    """Atomically write JSON to ``output_path`` via a sibling temp file."""
    output_path.parent.mkdir(parents=True, exist_ok=True)
    data = json.dumps(payload, indent=2) + "\n"
    fd, tmp_name = tempfile.mkstemp(
        prefix=f".{output_path.name}.", suffix=".tmp", dir=str(output_path.parent)
    )
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as fp:
            fp.write(data)
        os.replace(tmp_name, output_path)
    except Exception:
        try:
            os.unlink(tmp_name)
        except OSError:
            pass
        raise


class _CtypesZmqSubscriber:
    """Minimal fallback ZMQ SUB wrapper using libzmq.so when pyzmq is absent."""

    ZMQ_SUB = 2
    ZMQ_SUBSCRIBE = 6
    ZMQ_RCVTIMEO = 27
    ZMQ_LINGER = 17
    ZMQ_RCVMORE = 13

    def __init__(self, endpoint: str, topic: bytes, rcv_timeout_ms: int = 1000):
        lib_name = ctypes.util.find_library("zmq") or "libzmq.so"
        self._lib = ctypes.CDLL(lib_name)
        self._lib.zmq_ctx_new.restype = ctypes.c_void_p
        self._lib.zmq_socket.argtypes = [ctypes.c_void_p, ctypes.c_int]
        self._lib.zmq_socket.restype = ctypes.c_void_p
        self._lib.zmq_connect.argtypes = [ctypes.c_void_p, ctypes.c_char_p]
        self._lib.zmq_setsockopt.argtypes = [
            ctypes.c_void_p, ctypes.c_int, ctypes.c_void_p, ctypes.c_size_t
        ]
        self._lib.zmq_getsockopt.argtypes = [
            ctypes.c_void_p, ctypes.c_int, ctypes.c_void_p, ctypes.POINTER(ctypes.c_size_t)
        ]
        self._lib.zmq_recv.argtypes = [
            ctypes.c_void_p, ctypes.c_void_p, ctypes.c_size_t, ctypes.c_int
        ]
        self._lib.zmq_close.argtypes = [ctypes.c_void_p]
        self._lib.zmq_ctx_term.argtypes = [ctypes.c_void_p]

        self._ctx = self._lib.zmq_ctx_new()
        self._sock = self._lib.zmq_socket(self._ctx, self.ZMQ_SUB)
        timeout = ctypes.c_int(rcv_timeout_ms)
        linger = ctypes.c_int(200)
        self._lib.zmq_setsockopt(self._sock, self.ZMQ_RCVTIMEO, ctypes.byref(timeout), ctypes.sizeof(timeout))
        self._lib.zmq_setsockopt(self._sock, self.ZMQ_LINGER, ctypes.byref(linger), ctypes.sizeof(linger))
        self._lib.zmq_setsockopt(self._sock, self.ZMQ_SUBSCRIBE, topic, len(topic))
        if self._lib.zmq_connect(self._sock, endpoint.encode("utf-8")) != 0:
            raise RuntimeError(f"Failed to connect to {endpoint}")
        self._buf = ctypes.create_string_buffer(512 * 1024)

    def recv_multipart(self) -> Optional[List[bytes]]:
        parts: List[bytes] = []
        while True:
            n = self._lib.zmq_recv(self._sock, self._buf, len(self._buf), 0)
            if n < 0:
                return None if not parts else parts
            parts.append(self._buf.raw[:n])
            more = ctypes.c_int(0)
            more_sz = ctypes.c_size_t(ctypes.sizeof(more))
            self._lib.zmq_getsockopt(self._sock, self.ZMQ_RCVMORE, ctypes.byref(more), ctypes.byref(more_sz))
            if more.value == 0:
                return parts

    def close(self) -> None:
        self._lib.zmq_close(self._sock)
        self._lib.zmq_ctx_term(self._ctx)


def make_subscriber(endpoint: str, topic: bytes, rcv_timeout_ms: int = 1000) -> Any:
    try:
        import zmq  # type: ignore

        ctx = zmq.Context()
        sock = ctx.socket(zmq.SUB)
        sock.setsockopt(zmq.RCVTIMEO, rcv_timeout_ms)
        sock.setsockopt(zmq.LINGER, 200)
        sock.setsockopt(zmq.SUBSCRIBE, topic)
        sock.connect(endpoint)

        class _PyZmqSub:
            def recv_multipart(self) -> Optional[List[bytes]]:
                try:
                    return sock.recv_multipart()
                except zmq.Again:
                    return None

            def close(self) -> None:
                sock.close()
                ctx.term()

        return _PyZmqSub()
    except ImportError:
        logging.info("pyzmq not installed; using ctypes libzmq fallback")
        return _CtypesZmqSubscriber(endpoint, topic, rcv_timeout_ms=rcv_timeout_ms)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Subscribe to caobs_server ods_status_json and write ods.json"
    )
    parser.add_argument("--host", default="127.0.0.1", help="caobs_server host")
    parser.add_argument("--base-port", type=int, default=32000, help="ZMQ_BASE_PORT")
    parser.add_argument("--user-offset", type=int, default=0, help="caobs_server -u offset")
    parser.add_argument("--output", default=DEFAULT_OUTPUT, help="Output ods.json path")
    parser.add_argument(
        "--include-askap", action="store_true", help="Also merge ASKAP ODS status"
    )
    parser.add_argument(
        "--askap-endpoint", default=DEFAULT_ASKAP_ENDPOINT, help="ASKAP status URL"
    )
    parser.add_argument(
        "--askap-interval", type=float, default=30.0, help="ASKAP poll interval (s)"
    )
    parser.add_argument(
        "--once", action="store_true", help="Write one ods.json update and exit"
    )
    parser.add_argument(
        "--timeout", type=float, default=60.0, help="Timeout for --once mode (s)"
    )
    parser.add_argument("-v", "--verbose", action="store_true", help="Debug logging")
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    logging.basicConfig(
        level=logging.DEBUG if args.verbose else logging.INFO,
        format="%(asctime)s [%(levelname)s] %(message)s",
    )

    pub_port = args.base_port + args.user_offset + PUB_PORT_OFFSET
    endpoint = f"tcp://{args.host}:{pub_port}"
    output_path = Path(args.output)
    askap = AskapOdsFetcher(args.askap_endpoint) if args.include_askap else None
    last_askap_poll = 0.0
    askap_entry: Optional[Dict[str, Any]] = None

    stop = False

    def _handle_sig(signum: int, _frame: Any) -> None:
        nonlocal stop
        logging.info("Received signal %d; shutting down", signum)
        stop = True

    signal.signal(signal.SIGINT, _handle_sig)
    signal.signal(signal.SIGTERM, _handle_sig)

    logging.info("Subscribing to %s topic=%s -> %s", endpoint, ODS_TOPIC.decode(), output_path)
    sub = make_subscriber(endpoint, ODS_TOPIC, rcv_timeout_ms=1000)
    deadline = time.time() + args.timeout if args.once else None

    try:
        while not stop:
            if deadline is not None and time.time() > deadline:
                logging.error("Timed out waiting for ods_status_json")
                return 1

            parts = sub.recv_multipart()
            if not parts or len(parts) != 2 or parts[0] != ODS_TOPIC:
                continue

            try:
                payload = json.loads(parts[1].decode("utf-8"))
            except Exception as exc:
                logging.warning("Invalid ODS JSON frame: %s", exc)
                continue

            ods_data = list(payload.get("ods_data") or [])
            if askap is not None:
                now = time.time()
                if now - last_askap_poll >= args.askap_interval:
                    askap_entry = askap.fetch()
                    last_askap_poll = now
                if askap_entry is not None:
                    ods_data.append(askap_entry)

            atomic_write_json(output_path, {"ods_data": ods_data})
            logging.info("Wrote %d ODS entries to %s", len(ods_data), output_path)
            if args.once:
                return 0
    finally:
        sub.close()
    return 0


if __name__ == "__main__":
    sys.exit(main())
