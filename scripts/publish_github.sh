#!/usr/bin/env bash
# Create a fresh repository and a draft release only on an explicit execution.
set -euo pipefail
repo= tag=v2.0 execute=0 scope=--private root=
while (( $# ));do
    case $1 in
        --execute) execute=1;;
        --repo) repo=$2;shift;;
        --root) root=$2;shift;;
        --tag) tag=$2;shift;;
        --public|--private) scope=$1;;
        --draft) :;;
        *) echo "Unknown option $1" >&2;exit 2;;
    esac
    shift
done
cd "$(dirname "$0")/.."
if [[ -n $root ]];then
    assets="$(cd "$root/github_release_assets" && pwd)"
    (cd "$assets" && shasum -a 256 -c SHA256SUMS.txt)
fi
echo "Repository visibility $scope, release draft $tag"
if (( !execute ));then echo "Offline plan only. No repository or release created.";exit;fi
[[ -n $root && $repo =~ ^[A-Za-z0-9_.-]+/[A-Za-z0-9_.-]+$ && $tag != -* ]] || { echo "Specify --repo OWNER/NAME --root /path/to/package" >&2;exit 2; }
[[ $(git rev-parse --show-toplevel) == "$PWD" && -z $(git status --porcelain) ]] || { echo 'Use the clean independent release repository' >&2;exit 1; }
test -z "$(git remote)" || { echo "Use a new repository with no existing remotes" >&2;exit 1; }
gh repo create "$repo" "$scope" --source=. --remote=origin --push
gh release create "$tag" "$assets"/* --repo "$repo" --draft --title 'Zavitan near-T2T assembly v2' --notes 'See README.md for reconstruction, assembly scope and QC.'
