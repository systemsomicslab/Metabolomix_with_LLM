"""生データフォルダpipelineの独立ワーカー（CLIエントリ）。

**sessionを一切importしない。** `metabolomix.core.session_state` / `metabolomix.core.mcp_core` /
`metabolomix.tools.*` はここからimportしてはいけない（`tests/test_pipeline_engine.py` が
ASTで検査する）。解析の進行はすべて `pipeline-run.json`（`metabolomix.pipeline.store`）に
住み、MCPサーバの共有sessionへは一切触れない。

実際の工程handler一式（`build_handlers`）はTask18の `metabolomix.pipeline.service` が
実装する。ここでは意図的に**遅延import**にする——モジュール読込時点（`python -m` の
import、あるいは本モジュールをASTだけ検査する試験）で `service.py` の不在により
落ちないようにするため。Task18が実装するまで、このモジュールはpublicなMCPツールへ
登録しない（brief拘束）。

CLI:

    python -m metabolomix.pipeline.worker --pipeline <pipeline_root>

試験専用の注入口は持たない。任意のimport名・コマンド・環境変数を受け付ける
入力経路は一切作らない——それ自体がコード実行の入口になる（brief拘束）。
engineを注入handlerで検証する試験は、この production worker とは別の
`tests/pipeline_worker_harness.py` を使う（MCPからは到達できない試験専用の経路）。
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

__all__ = ["main", "run_worker"]


def run_worker(pipeline_path: Path) -> dict:
    """本番handler一式（Task18 `build_handlers`）でrun_engineを1回分進める。

    importをここへ遅延させているのは、`metabolomix.pipeline.service` が無くても
    本モジュール自体のimport（や、それを静的にASTだけ検査する試験）を
    壊さないため。

    起動直後に自分がまだ Windows の Job に入っているか（`IsProcessInJob(自分, NULL)`）と、
    入っていれば直近の Job の制限（`process_control.current_job_state`）を確かめて
    `run_engine` に渡す。閉じたら止めるかが分からない Job に入っていれば、run の記録に
    `WORKER_IN_JOB` の警告が残る（`engine.worker_in_job_warning`）。
    """
    from metabolomix.core.process_control import current_job_state
    from metabolomix.core.version import capture_build_info
    from metabolomix.pipeline.engine import run_engine
    from metabolomix.pipeline.service import build_handlers  # Task18が実装する

    # この worker が動かすコードの版を起動の時に 1 度だけ測る（run の記録と受領に書く）。
    capture_build_info()

    handlers = build_handlers()
    # 切り離し起動で Job から抜けきれたか（何段目の Job でも）を自分で確かめて記録に残す。
    return run_engine(Path(pipeline_path), handlers, worker_job=current_job_state())


def main(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(
        prog="metabolomix.pipeline.worker",
        description="pipeline-run.json を1回分進める独立ワーカー（sessionを持たない）。")
    parser.add_argument("--pipeline", required=True,
                        help="pipeline_root（pipeline-run.json のあるディレクトリ）")
    args = parser.parse_args(argv)

    result = run_worker(Path(args.pipeline))
    print(f"status={result.get('status')}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
