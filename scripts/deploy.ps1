<#
.SYNOPSIS
  解析に使う MCP サーバの「配布の写し」を作る・進める（動かす道具と作る道具を分ける）。

.DESCRIPTION
  開発の木（main の作業ツリー）からサーバを直に動かすと、run の最中のコミットや書き換えが、関数の中の
  遅い import を通して走っているプロセスに混ざる（r2 の再解析、2026-11-25）。そこでサーバは、決めた
  コミットに置いた別の作業ツリー（git worktree、detached HEAD）から動かし、更新は run の合間にこの
  スクリプトで行う。

  開発の木のどこからでも実行できる:
    powershell -ExecutionPolicy Bypass -File scripts\deploy.ps1                 # 手元の main へ作る・進める
    powershell -ExecutionPolicy Bypass -File scripts\deploy.ps1 -Commit aa1956f # 決めたコミットへ
    powershell -ExecutionPolicy Bypass -File scripts\deploy.ps1 -Status         # いまの版だけ見る

  やること:
  1. 写しのフォルダ（既定は開発の木の隣の ms-data-parser-deploy）が無ければ `git worktree add --detach`
     で作り、あれば未コミットの変更が無いことを確かめてから `git checkout --detach <commit>` で進める。
  2. 写しのフォルダから起動したプロセス（サーバ・pipeline の worker）が動いていれば止める（-Force で無視）。
     動いているサーバの裏でコードを差し替えると、import 済みのモジュールと新しいコードが混ざる。
  3. 依存のロック（uv.lock / requirements.lock.txt / pyproject.toml）が変わったか、.venv が無ければ、
     写しの中で setup.ps1 -ConfigPath <設定ファイル> を回す（.venv は写しごとに持つ）。
  4. 設定ファイルは開発の木の lipidmix.local.toml を指す（LIPIDMIX_CONFIG）。Console のロック
     （data/.msdial-console.lock）と参照ライブラリのキャッシュは設定ファイルのフォルダに付くので、
     開発の木・worktree・写しのサーバと worker で 1 つを共有する。
  5. 進めた記録を設定ファイルのフォルダの data/deploy-history.jsonl に 1 行足し、Claude Desktop の
     設定に貼る断片を表示する。r/renv.lock が変わったら Rscript r/setup.R を写しで回すよう知らせる。

  サーバの版は起動の時に 1 度だけ測られ、統計の記録・報告の見出し・pipeline の記録などに残る
  （metabolomix/core/version.py）。写しを進めたら MCP クライアント（Claude Desktop）を再起動する。

.PARAMETER Commit
  写しを置くコミット（ブランチ名・タグ・SHA）。既定は main。

.PARAMETER Path
  写しのフォルダ。既定は開発の木の親フォルダの ms-data-parser-deploy。

.PARAMETER Config
  写しのサーバが読む設定ファイル。既定は開発の木の lipidmix.local.toml（まだ無くても指す）。

.PARAMETER Force
  写しから起動したプロセスが動いていても進める（run の途中なら版が混ざる）。

.PARAMETER Status
  何も変えず、写しの版と、写しから動いているプロセスを表示する。
#>
param(
    [string]$Commit = 'main',
    [string]$Path,
    [string]$Config,
    [switch]$Force,
    [switch]$Status
)
# 'Stop' にしない: Windows PowerShell 5.1 は native コマンドの stderr を終了エラーにするため（setup.ps1 と同じ）。
$ErrorActionPreference = 'Continue'
# 写しから起動したプロセスの照合（Test-StartedUnder。区切りをそろえて比べる）
. (Join-Path $PSScriptRoot 'deploy_process.ps1')

function Fail([string]$message) {
    Write-Host "[deploy] 失敗: $message" -ForegroundColor Red
    exit 1
}

function Invoke-Git {
    param([string]$Dir, [string[]]$GitArgs)
    $out = & git -C $Dir @GitArgs 2>$null
    if ($LASTEXITCODE -ne 0) { return $null }
    return (($out | Out-String).Trim())
}

# --- 開発の木（main の作業ツリー）を決める ---
$common = Invoke-Git $PSScriptRoot @('rev-parse', '--path-format=absolute', '--git-common-dir')
if (-not $common) { Fail 'git のリポジトリの中で実行してください（scripts\deploy.ps1）。' }
$common = [System.IO.Path]::GetFullPath($common)
$devRoot = Split-Path -Parent $common
if (-not $Path) { $Path = Join-Path (Split-Path -Parent $devRoot) 'ms-data-parser-deploy' }
if (-not $Config) { $Config = Join-Path $devRoot 'lipidmix.local.toml' }
$Path = [System.IO.Path]::GetFullPath($Path)
$Config = [System.IO.Path]::GetFullPath($Config)

function Get-DeployProcesses {
    # 写しのフォルダから起動したプロセス（サーバ・worker・中継）。コマンド行で見分ける（区切りはスラッシュでも
    # 逆スラッシュでもよい。Claude Desktop の設定の例はスラッシュで書く）。
    try {
        return @(Get-CimInstance Win32_Process -ErrorAction Stop |
            Where-Object { Test-StartedUnder $_.CommandLine $Path } |
            Where-Object { $_.ProcessId -ne $PID })
    } catch {
        return @()
    }
}

$exists = Test-Path -LiteralPath (Join-Path $Path '.git')
if ($Status) {
    if (-not $exists) { Write-Host "[deploy] 写しはまだありません: $Path"; exit 0 }
    $head = Invoke-Git $Path @('rev-parse', 'HEAD')
    $dirty = Invoke-Git $Path @('status', '--porcelain')
    $behind = Invoke-Git $Path @('rev-list', '--count', 'HEAD..main')
    Write-Host "[deploy] 写し       : $Path"
    Write-Host "[deploy] コミット   : $head$(if ($dirty) { '（未コミットの変更あり）' })"
    Write-Host "[deploy] main との差: $behind コミット遅れ"
    foreach ($p in (Get-DeployProcesses)) { Write-Host "[deploy] 動いているプロセス: pid=$($p.ProcessId) $($p.Name)" }
    exit 0
}

$target = Invoke-Git $devRoot @('rev-parse', '--verify', "$Commit^{commit}")
if (-not $target) { Fail "コミットが見つかりません: $Commit" }

$procs = Get-DeployProcesses
if ($procs.Count -gt 0) {
    $list = ($procs | ForEach-Object { "pid=$($_.ProcessId) $($_.Name)" }) -join ', '
    if (-not $Force) {
        Fail ("写しから起動したプロセスが動いています（$list）。run の合間に、MCP クライアントを閉じてから" +
              '実行してください（動いているサーバの裏でコードを差し替えると版が混ざります）。止めずに進めるなら -Force。')
    }
    Write-Host "[deploy] 注意: 動いているプロセスがあります（$list）。-Force で進めます。" -ForegroundColor Yellow
}

$previous = $null
if (-not $exists) {
    if (Test-Path -LiteralPath $Path) { Fail "写しのフォルダが git の作業ツリーではありません: $Path" }
    Write-Host "[deploy] 写しを作ります: $Path（$Commit = $($target.Substring(0, 7))）"
    & git -C $devRoot worktree add --detach $Path $target
    if ($LASTEXITCODE -ne 0) { Fail 'git worktree add が失敗しました。' }
} else {
    $theirs = Invoke-Git $Path @('rev-parse', '--path-format=absolute', '--git-common-dir')
    if (-not $theirs -or [System.IO.Path]::GetFullPath($theirs) -ne $common) {
        Fail "写しのフォルダが別のリポジトリの作業ツリーです: $Path"
    }
    $dirty = Invoke-Git $Path @('status', '--porcelain')
    if ($dirty) {
        Fail "写しに未コミットの変更があります（写しは編集しない）。git -C `"$Path`" status で確かめてください。"
    }
    $previous = Invoke-Git $Path @('rev-parse', 'HEAD')
    if ($previous -eq $target) {
        Write-Host "[deploy] 写しは既に $($target.Substring(0, 7)) にあります。"
    } else {
        & git -C $Path checkout --quiet --detach $target
        if ($LASTEXITCODE -ne 0) { Fail 'git checkout が失敗しました。' }
        Write-Host "[deploy] 写しを進めました: $($previous.Substring(0, 7)) -> $($target.Substring(0, 7))"
    }
}

# --- 依存 ---
$needSetup = -not (Test-Path -LiteralPath (Join-Path $Path '.venv'))
$rChanged = $false
if ($previous -and $previous -ne $target) {
    $changed = Invoke-Git $Path @('diff', '--name-only', $previous, $target, '--',
                                  'uv.lock', 'requirements.lock.txt', 'pyproject.toml', 'r/renv.lock')
    if ($changed) {
        $files = @($changed -split "`r?`n")
        if ($files | Where-Object { $_ -ne 'r/renv.lock' }) { $needSetup = $true }
        if ($files -contains 'r/renv.lock') { $rChanged = $true }
    }
}
if ($needSetup) {
    Write-Host '[deploy] 写しの .venv を揃えます（setup.ps1）。'
    & powershell -NoProfile -ExecutionPolicy Bypass -File (Join-Path $Path 'setup.ps1') -ConfigPath $Config
    if ($LASTEXITCODE -ne 0) { Fail '写しの setup が失敗しました（上の出力）。' }
}

# --- 記録 ---
$historyDir = Join-Path (Split-Path -Parent $Config) 'data'
try {
    New-Item -ItemType Directory -Force -Path $historyDir | Out-Null
    $entry = [ordered]@{
        at = (Get-Date).ToUniversalTime().ToString('yyyy-MM-ddTHH:mm:ssZ')
        path = $Path
        from = $previous
        to = $target
        requested = $Commit
        forced = [bool]($Force -and $procs.Count -gt 0)
    }
    # BOM なしの UTF-8 で 1 行足す（Windows PowerShell 5.1 の Add-Content -Encoding UTF8 は新しいファイルの先頭に
    # BOM を書き、1 行目が JSON として読めなくなる。PM レビューの 18）
    [System.IO.File]::AppendAllText((Join-Path $historyDir 'deploy-history.jsonl'),
        (($entry | ConvertTo-Json -Compress) + "`n"), (New-Object System.Text.UTF8Encoding $false))
} catch {
    Write-Host "[deploy] 注意: 進めた記録を書けませんでした（$historyDir）。" -ForegroundColor Yellow
}

$python = (Join-Path $Path '.venv\Scripts\python.exe') -replace '\\', '/'
$server = (Join-Path $Path 'server.py') -replace '\\', '/'
$configPosix = $Config -replace '\\', '/'
Write-Host ''
Write-Host "[deploy] 写し     : $Path"
Write-Host "[deploy] コミット : $target"
$configNote = if (Test-Path -LiteralPath $Config) { '' } else { '（まだありません。雛形 lipidmix.example.toml を写して書く）' }
Write-Host "[deploy] 設定     : $Config$configNote"
if ($rChanged) {
    Write-Host ('[deploy] r/renv.lock が変わりました。パスウェイ投影をローカルの R で使うなら、' +
                '写しで Rscript r/setup.R を回してください。') -ForegroundColor Yellow
}
Write-Host ''
Write-Host '[deploy] Claude Desktop の claude_desktop_config.json の mcpServers の ms-data-parser を次にします（初回だけ）:'
$snippet = [ordered]@{
    'ms-data-parser' = [ordered]@{
        command = $python
        args = @('-u', $server)
        env = [ordered]@{ PYTHONIOENCODING = 'utf-8'; LIPIDMIX_CONFIG = $configPosix }
    }
}
Write-Host ($snippet | ConvertTo-Json -Depth 4)
Write-Host ''
Write-Host '[deploy] 反映するには MCP クライアント（Claude Desktop）を再起動してください。'
