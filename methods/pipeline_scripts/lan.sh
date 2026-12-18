# Sourced on the Mac. Only the .149 session running a transfer receives the agent.
base=/srv/zavitan/work
acc=$base/04_gapclose/accel
ssd=/srv/zavitan/ssd/Zavitan_T2T_v2_accel51
root=/srv/zavitan/ssd/Zavitan_T2T_v2_eviann51
gene=$base/08_gene_tcar
prod=$root/production
ssh_opts=(-o BatchMode=yes -o UpdateHostKeys=no -o StrictHostKeyChecking=yes -o ConnectTimeout=15 -o ServerAliveInterval=20 -o ServerAliveCountMax=6)
remote(){
  local host=$1 cmd=$2 rc=0 tries
  for tries in {1..12}; do
    rc=0
    ssh "${ssh_opts[@]}" "zav-node-$host" "$cmd" || rc=$?
    if (( rc != 255 )); then return "$rc"; fi
    sleep 10
  done
  return 255
}
direct(){
  ssh -A "${ssh_opts[@]}" zav-node-149 "set -eo pipefail; peer(){ ssh -o BatchMode=yes -o UpdateHostKeys=no -o StrictHostKeyChecking=yes -o ConnectTimeout=15 -o ServerAliveInterval=20 -o ServerAliveCountMax=6 zav-node-${peer_host_id:-51} \"\$@\"; }; $1"
}
choose_link(){
  if [[ ${ZAV_FORWARD_AGENT:-0} == 1 ]] && direct 'peer true' </dev/null; then link=lan; else link=mac; fi
  echo "$(date) transfer route $link"
}
# Paths passed by the project contain no shell metacharacters.
transfer(){
  local from=$1 src=$2 to=$3 dst=$4 size send finish attempt state tmp
  local reader=cat writer=cat digest= verify=
  local peer_host_id=${peer_host_id:-51} hash=md5sum
  if [[ $from == 47 ]]; then hash='nice -n 10 md5sum'; peer_host_id=47; fi
  if [[ $to == 47 ]]; then peer_host_id=47; fi
  if [[ ${5:-} == md5 ]]; then
    digest=$(remote "$from" "$hash $src" | cut -c1-32) || return 1
    [[ $digest =~ ^[0-9a-f]{32}$ ]] || return 1
    echo "$(date) $src md5=$digest"
    hash=md5sum
    if [[ $to == 47 ]]; then hash='nice -n 10 md5sum'; fi
    verify=" && test \$($hash $dst | cut -c1-32) = $digest"
  fi
  if [[ $from == 47 ]]; then reader='nice -n 10 cat'; fi
  if [[ $to == 47 ]]; then writer='nice -n 10 cat'; fi
  for attempt in {1..10}; do
    size=$(remote "$from" "stat -Lc%s $src" 2>/dev/null || echo 0)
    if [[ $size -le 0 ]]; then sleep 10; continue; fi
    send="if test -f $dst && test \$(stat -c%s $dst) = $size$verify; then echo present
      else mkdir -p $(dirname "$dst"); echo needed; fi"
    state=$(remote "$to" "$send" 2>/dev/null || echo retry)
    if [[ $state == present ]]; then return 0; fi
    if [[ $state == retry ]]; then sleep 10; continue; fi
    tmp="$dst.tmp.$$.$attempt"
    finish="test \$(stat -c%s $tmp) = $size${verify//$dst/$tmp} && mv -f $tmp $dst"
    choose_link >/dev/null 2>&1 || true
    if [[ ${link:-mac} == lan && $attempt -le 3 ]]; then
      if [[ $from == 47 && $to == 51 ]]; then
        # Both peers trust the Mac agent on .149. Stream through it without a disk copy.
        if direct "peer '$reader $src' | ssh ${ssh_opts[*]} zav-node-51 '$writer >$tmp'" && remote "$to" "$finish"; then return 0; fi
      elif [[ $from == 149 ]]; then
        if direct "peer '$writer >$tmp' <$src" && remote "$to" "$finish"; then return 0; fi
      else
        if direct "peer '$reader $src' >$tmp" && remote "$to" "$finish"; then return 0; fi
      fi
      remote "$to" "rm -f $tmp" 2>/dev/null || true
      echo "$(date) direct copy attempt $attempt interrupted for $src, retrying..." >&2
      sleep 10
      continue
    fi
    # A broken binary stream must be restarted from byte zero, never appended.
    if (set -o pipefail
        ssh "${ssh_opts[@]}" "zav-node-$from" "$reader $src" |
          ssh "${ssh_opts[@]}" "zav-node-$to" "$writer >$tmp") && remote "$to" "$finish"; then return 0; fi
    remote "$to" "rm -f $tmp" 2>/dev/null || true
    echo "$(date) transfer attempt $attempt failed for $src -> $to:$dst, sleeping 15s..." >&2
    sleep 15
  done
  return 1
}
await_file(){
  while [[ $(remote "$1" "if test -f $2; then echo yes; else echo no; fi" || echo disconnected) != yes ]]; do sleep 45; done
}

# A disconnected screen can leave its Mac bash process alive. Hold one BSD lock
# per bridge for the lifetime of the shell, including outstanding copies.
bridge_lock(){
  local name=${0##*/}
  exec 8>>"../${name%.sh}.log"
  /usr/bin/python3 -c 'import fcntl
try:
    fcntl.flock(8,fcntl.LOCK_EX|fcntl.LOCK_NB)
except BlockingIOError:
    raise SystemExit("Bridge is already running")'
}
