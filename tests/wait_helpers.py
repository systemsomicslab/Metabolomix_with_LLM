"""呼び出しの待ちの秒数（r2 の 10。引数でなく `handle_dispatch.CALL_WAIT_SECONDS` と
`pending_loads.POLL_WAIT_SECONDS`）を、1 回の呼び出しの間だけ変える。"""
from __future__ import annotations

from metabolomix.core import handle_dispatch, pending_loads


def _waited(seconds, fn, *args, **kwargs):
    """`fn(*args, **kwargs)` を、呼び出しの待ちと受付を引く待ちを `seconds` 秒にして呼ぶ。"""
    saved = handle_dispatch.CALL_WAIT_SECONDS, pending_loads.POLL_WAIT_SECONDS
    handle_dispatch.CALL_WAIT_SECONDS = pending_loads.POLL_WAIT_SECONDS = float(seconds)
    try:
        return fn(*args, **kwargs)
    finally:
        handle_dispatch.CALL_WAIT_SECONDS, pending_loads.POLL_WAIT_SECONDS = saved
