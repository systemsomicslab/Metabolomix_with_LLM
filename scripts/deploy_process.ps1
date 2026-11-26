<#
.SYNOPSIS
  配布の写し（scripts/deploy.ps1）が、写しのフォルダから起動したプロセスを見分ける照合。

.DESCRIPTION
  deploy.ps1 が dot-source する（テストもこれだけを読み込んで照合を確かめる）。Claude Desktop の設定の例は
  区切りをスラッシュで書く（C:/Users/.../ms-data-parser-deploy/server.py）ので、逆スラッシュの写しのパスと
  そのまま比べると、動いているサーバを見落とす（PM レビューの 5）。両側の区切りを逆スラッシュにそろえ、
  大文字小文字を区別せず、パスの後ろが区切り・引用符・空白・行末のときだけ一致とする（ms-data-parser-deploy2
  のような隣のフォルダを拾わない）。
#>

function Test-StartedUnder {
    param([string]$CommandLine, [string]$Dir)
    if (-not $CommandLine -or -not $Dir) { return $false }
    $line = $CommandLine -replace '/', '\'
    $root = ($Dir -replace '/', '\').TrimEnd('\')
    if (-not $root) { return $false }
    $pattern = [regex]::Escape($root) + '(?=[\\"'' ]|$)'
    return [regex]::IsMatch($line, $pattern, [System.Text.RegularExpressions.RegexOptions]::IgnoreCase)
}
