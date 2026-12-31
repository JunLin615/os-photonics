# Project environments / 项目复算环境

From a clean matching checkout after installation, use new local names.

```sh
printf '{"name":"synthetic","revisions":{"os-photonics":"%s"},"packages":["os-physics"]}\n' "$(git rev-parse HEAD)" > project.json
echo '{"id":"A","request":{"task":"film","wavelength_nm":532,"polarization":"s","substrate_n":1.5}}' | python -I -m os_photonics.archive run run.zip --source synthetic --project project.json
python -I -m os_photonics.archive environment run.zip
python -I -m os_photonics.archive replay run.zip --atol 0 --rtol 0
```

Pass the same JSON object to archive.write as project. Include an
os-physics revision when relevant. Full commit IDs are caller declarations.
For a trusted ZIP, project.compare(archive.index(filename)) checks installed
Python and kernel source digests, Python, Node, platform, named distribution
versions (null if absent) and selected numerical thread variables. Exit 1
on differences or unrecorded legacy environments. Review changes before
replaying. Reinstall from retained checkouts and local wheels as needed.
No dependency downloads or automatic execution from the archive. Retain
build flags, system libraries, input data and package artifacts separately.
A match does not verify commit identity, hardware or numerical accuracy.

项目元数据可随原归档写入。提交号由调用者提供，联算请另列 Physics 提交。
环境核对列出源码、运行时、指定包版本和数值线程设置的逐项差异。缺包记空，
旧档未记录时也返回非零。仍可另行复算。请另存依赖包、原始数据、系统库与
编译条件。仅打开可信档案，核对相同不能证明实际提交、数值精度或设备性能。

Set "native" to true in project JSON to record Python compiler, extension
ABI, detected libc and SHA-256 of installed extension and shared-library
files listed by the selected distributions. This reads local binaries on
capture and comparison without importing the modules. Null means no file
list or unreadable digest. An empty list means no matching names. It does
not inventory dynamically loaded system libraries or recover build flags.

项目配置加 native=true 可选记 Python 编译器、扩展 ABI、libc 及包清单中
原生扩展和共享库的文件名与内容摘要。只读本地文件，可能较慢。空值表示
无清单或无法读取，空列表表示未匹配。实际装载库与构建参数仍须另存。
