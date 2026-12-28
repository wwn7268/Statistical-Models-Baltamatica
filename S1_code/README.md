# S1　北太天元 C-BEX 工具箱

论文第 5 节、表 4 和附录 A 涉及 10 类任务、18 个 C 函数。[源码树](c_bex_sources/Baltamatica_C_BEX_Toolbox/)包含每组的 C 源码、编译入口和小数据测试。[函数清单](../S6_documentation/function_manifest.tsv)给出复杂度、主要输出、适用限制和源码路径。复算论文表 7 请使用 [S3](../S3_benchmarks/)，无需先编译工具箱。

## 第 5.3 节最小入口示例

[first_double.c](minimal_example/first_double.c) 对应正文示例，不计入附录的 18 个函数。配置好下文的编译环境后，在 `minimal_example` 的独立副本中放入 [build_bex.cmd](c_bex_sources/Baltamatica_C_BEX_Toolbox/build_bex.cmd)，在该副本的 PowerShell 执行：

```powershell
.\build_bex.cmd first_double.c
& "$env:BALTAMATICA_HOME\lib\baltamaticaCLI.exe" -nodesktop -m check_first_double.m
```

看到 `FIRST_DOUBLE_PASS` 表示非空矩阵返回首元素 3.25，空数组输入被拒绝。

## 在新电脑上准备环境

原实验使用 Windows 11 x64、北太天元 2025.0.0 和 SDK API 3.9。下列命令在 Windows PowerShell 中执行。启动时以仓库根目录为当前目录。

- 将环境变量 `BALTAMATICA_HOME` 设为本机安装根目录。测试要求其中有 `lib\baltamaticaCLI.exe`，源码编译还需 `lib\bex.exe` 和配套 SDK。
- 重编需安装 Visual Studio 2022 或 Build Tools 2022 的 MSVC x64/x86 C++ 工具和 Windows SDK。原实验使用 MSVC 19.44。[编译脚本](c_bex_sources/Baltamatica_C_BEX_Toolbox/build_bex.cmd)通过 Visual Studio Installer 的 `vswhere.exe` 选择含 C++ 工具的最新安装，调用 `VC\Auxiliary\Build\vcvars64.bat`，再将 `CFLAGS=/O2 /std:c11` 传给 `bex.exe`。多版本共存时请核对输出中的实际编译器。
- 只测试[预编译文件](windows_x64_binaries/)时无需 MSVC。文件适用于上述 Windows x64 运行环境。平台、编译器或 SDK 变化时请重新编译并测试。

## 复制并运行

先在同一个 PowerShell 窗口中建立新的工作副本。将第一行的示例路径替换为本机安装位置。以下设置只影响当前会话。

```powershell
$env:BALTAMATICA_HOME = 'C:\Applications\Baltamatica'
$cli = Join-Path $env:BALTAMATICA_HOME 'lib\baltamaticaCLI.exe'
if (!(Test-Path -LiteralPath $cli)) { throw 'Check BALTAMATICA_HOME' }
$src = Resolve-Path 'S1_code\c_bex_sources\Baltamatica_C_BEX_Toolbox'
$work = Join-Path (Get-Location) ('reproduction_output\toolbox_' + (Get-Date -Format 'yyyyMMdd_HHmmss'))
New-Item -ItemType Directory -Path $work -ErrorAction Stop | Out-Null
Copy-Item -Path "$src\*" -Destination $work -Recurse -ErrorAction Stop
```

接下来任选一种方式准备模块。

**方式一，使用源码重编。** [build_all.cmd](c_bex_sources/Baltamatica_C_BEX_Toolbox/build_all.cmd)依次进入十个任务目录，调用各组的 `build.cmd`。每组生成的模块与 `smoke_test.m` 放在同一目录。

```powershell
$bex = Join-Path $env:BALTAMATICA_HOME 'lib\bex.exe'
$vswhere = Join-Path ${env:ProgramFiles(x86)} 'Microsoft Visual Studio\Installer\vswhere.exe'
if (!(Test-Path -LiteralPath $bex)) { throw 'Check the Baltamatica SDK' }
if (!(Test-Path -LiteralPath $vswhere)) { throw 'Check Visual Studio Installer' }
$vs = & $vswhere -latest -products '*' -requires Microsoft.VisualStudio.Component.VC.Tools.x86.x64 -property installationPath
if (!$vs -or !(Test-Path -LiteralPath "$vs\VC\Auxiliary\Build\vcvars64.bat")) { throw 'Check MSVC x64 tools' }
& "$work\build_all.cmd"
if ($LASTEXITCODE -ne 0) { throw 'Build failed' }
```

**方式二，使用归档的 Windows x64 模块。** 保持分组目录与源码树一一对应。

```powershell
Get-ChildItem -Directory 'S1_code\windows_x64_binaries' | ForEach-Object {
    $dest = Join-Path $work $_.Name
    Copy-Item -Path (Join-Path $_.FullName '*.bexw64') -Destination $dest -ErrorAction Stop
}
```

最后执行 [test_all.cmd](c_bex_sources/Baltamatica_C_BEX_Toolbox/test_all.cmd)。程序在每个任务目录启动一次北太天元命令行程序，运行该组的 `smoke_test.m`。以下命令同时核对模块数量、程序退出码和通过标记。

```powershell
$modules = @(Get-ChildItem -Path $work -Recurse -File -Filter '*.bexw64')
if ($modules.Count -ne 18) { throw 'Expected 18 modules in the working copy' }
$log = Join-Path $work 'smoke.log'
& "$work\test_all.cmd" | Tee-Object -FilePath $log
if ($LASTEXITCODE -ne 0) { throw 'Smoke test failed' }
$passed = @(Select-String -LiteralPath $log -Pattern '^SMOKE_PASS (0[1-9]|10) ' |
    ForEach-Object { $_.Matches[0].Groups[1].Value } | Sort-Object -Unique)
if ($passed.Count -ne 10) { throw 'Check smoke.log for missing groups' }
Write-Output "Passed 10 groups. Log saved to $log"
```

[测试范围与历史日志](testing_protocol.md)说明这些测试可以核对的数值结果。单独编译某一组时，先进入工作副本内对应的任务目录，再执行 `.\build.cmd`，以便脚本能定位上一级的 `build_bex.cmd`。

`build_scripts/` 和 `smoke_tests/` 是为查阅而单独整理的脚本副本，目录内没有配套 C 源码或编译产物。实际运行请使用上面的完整源码树。
