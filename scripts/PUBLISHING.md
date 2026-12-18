# Preparing a release | 发布准备

This document describes the offline checks and optional draft preparation helpers. The repository manifest lists each release asset with its size and digests. Keep credentials and platform settings outside the repository.

### Offline checks

Run from the release root. Use an absolute path to the package root containing the two genome archives and the `github_release_assets` directory.

```bash
bash scripts/publish_github.sh --private --draft
python3 scripts/publish_zenodo.py --draft
python3 scripts/publish_figshare.py --draft
```

Adding `--root "$PACKAGE_ROOT"` verifies on-disk assets without network calls. The manifest distinguishes repository figures copied for inspection from the compressed data packages intended for each archive. Keep the checksum files with the downloads.

### After authorization

* GitHub uses the authenticated [GitHub CLI repository command](https://cli.github.com/manual/gh_repo_create) and creates a [draft release](https://cli.github.com/manual/gh_release_create). With `--repo OWNER/NAME --private --root "$PACKAGE_ROOT" --execute`, the script creates a new private repository, pushes the clean release checkout and stages the assets in a draft. A public repository requires an explicit visibility change using `--public`. An existing remote stops the creation script.
* Zenodo uses the [deposit and file API](https://developers.zenodo.org/). Provide a Zenodo metadata object containing the approved title, description, upload type, creators and rights settings. Set `ZENODO_ACCESS_TOKEN` in the environment. The optional `--reserve-doi` applies to a new draft.
* Figshare uses the [private article and multipart upload API](https://docs.figshare.com/). Provide the approved article metadata object, including a title and the applicable dataset and licensing settings. Set `FIGSHARE_TOKEN` in the environment. The optional `--reserve-doi` requests a reservation for the private article.

Both Python helpers require the requests package for execution. The execution options are `--draft --root "$PACKAGE_ROOT" --metadata /path/to/approved.json --execute`. Use `--resume ID` for a draft with previously completed files. The scripts skip matching checksums and stop on conflicts. A Figshare checksum may remain pending while the server processes the last part. Check that record before resuming. Public deposit publication is a separate action, outside these helpers.

如工作站使用受保护的环境文件，请在受信任的进程环境中加载变量。脚本不执行环境文件中的 shell 语句，不向仓库写入密钥。预留 DOI 与正式发布是两个不同状态。不要把草稿标识符写成公开数据链接。
