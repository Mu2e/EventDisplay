#!/bin/bash
# EventDisplayOnline.sh — run the EventDisplay as a client of an artdaq
# Dispatcher, after cleaning up stale art jobs left inside the dispatcher.
#
# The Mu2e/art environment must already be set up (mu2e and fhicl-get on PATH).
#
# Usage:
#   EventDisplayOnline.sh [-c <fcl>] [-p <port>] [-l <logdir>] [--clean-only] [--dry-run]
#
#   -c <fcl>        display fcl, a path or a name on FHICL_FILE_PATH
#                   (default: EventDisplay/examples/display_dispatcher.fcl)
#   -p <port>       HTTP port of the display (default: 8968), used when the
#                   script creates the .rootrc
#   -w <dir>        working dir to run the display in; uses <dir>/.rootrc if it
#                   exists, otherwise creates it (default: a temporary dir)
#   -l <logdir>     where to write the display log (default: current dir)
#   --clean-only    only clean up stale dispatcher jobs, don't start the display
#   --dry-run       show what would be killed, kill nothing, start nothing
#
# What it does:
#  1. Reads dispatcher host/port, data port and unique_label from the fcl.
#     Must run on the dispatcher's host (it manages the dispatcher's children).
#  2. Kills a previous display (mu2e) still using the same fcl.
#  3. Kills stale art jobs forked by the dispatcher:
#       - any job with our unique_label (left over from a previous display), and
#       - any job with no ESTABLISHED connection to its destination port
#         (its client is gone; it would keep spamming the dispatcher log).
#     Jobs whose config file is gone are reported but not touched.
#  4. Starts the display in the working dir (-w, or a temporary dir) whose
#     .rootrc fixes the HTTP port and makes ROOT print the URL instead of
#     opening a browser,
#     with DISPLAY unset (a forwarded X has no OpenGL), prints the URL, and on Ctrl-C / kill /
#     hangup kills the display and its dispatcher job (art's own shutdown
#     of the display hangs in endJob).

FCL=EventDisplay/examples/display_dispatcher.fcl
LOGDIR=$PWD
HTTP_PORT=8968
WORKDIR=""
CLEAN_ONLY=0
DRY_RUN=0

while [ $# -gt 0 ]; do
	case "$1" in
		-c) FCL="$2"; shift 2 ;;
		-p) HTTP_PORT="$2"; shift 2 ;;
		-w) WORKDIR="$2"; shift 2 ;;
		-l) LOGDIR="$2"; shift 2 ;;
		--clean-only) CLEAN_ONLY=1; shift ;;
		--dry-run) DRY_RUN=1; shift ;;
		-h|--help) sed -n '2,33p' "$0"; exit 0 ;;
		*) echo "Unknown option: $1"; exit 1 ;;
	esac
done

log() { echo "$(date +%H:%M:%S) EventDisplayOnline: $*"; }

# --- environment (must already be set up) ----------------------------------
for tool in mu2e fhicl-get; do
	command -v $tool >/dev/null 2>&1 || { log "$tool not on PATH; set up the Mu2e environment first"; exit 1; }
done

# --- locate the fcl: as given, else on FHICL_FILE_PATH ----------------------
if [ ! -f "$FCL" ]; then
	found=""
	IFS=: read -ra dirs <<<"$FHICL_FILE_PATH"
	for d in "${dirs[@]}"; do
		[ -n "$d" ] && [ -f "$d/$FCL" ] && { found="$d/$FCL"; break; }
	done
	[ -n "$found" ] || { log "fcl not found (cwd or FHICL_FILE_PATH): $FCL"; exit 1; }
	FCL=$found
fi
FCL=$(readlink -f "$FCL")

# --- read the fcl ----------------------------------------------------------
fget() { fhicl-get --atom-as "$1" "$2" "$FCL" 2>/dev/null; }
DISP_HOST=$(fget string source.dispatcherHost)
DISP_PORT=$(fget int source.dispatcherPort)
DATA_PORT=$(fget int source.transfer_plugin.port)
LABEL=$(fget string source.dispatcher_config.unique_label)
if [ -z "$DISP_PORT" ] || [ -z "$DATA_PORT" ] || [ -z "$LABEL" ]; then
	log "could not read dispatcherPort / transfer_plugin.port / unique_label from $FCL"
	exit 1
fi
log "fcl=$FCL dispatcher=$DISP_HOST:$DISP_PORT data_port=$DATA_PORT label=$LABEL"

DISP_PID=$(pgrep -f "^dispatcher -c id: $DISP_PORT " | head -1)
if [ -z "$DISP_PID" ]; then
	log "no dispatcher with id $DISP_PORT running on $(hostname -s); can't manage its art jobs"
	exit 1
fi
log "dispatcher pid $DISP_PID"

kill_pids() { # $1 = description, rest = pids
	local what=$1; shift
	[ $# -eq 0 ] && return
	if [ $DRY_RUN -eq 1 ]; then log "[dry-run] would kill $what: $*"; return; fi
	log "killing $what: $*"
	kill -TERM "$@" 2>/dev/null
	for _ in 1 2 3 4 5; do
		local alive=""
		for p in "$@"; do kill -0 "$p" 2>/dev/null && alive="$alive $p"; done
		[ -z "$alive" ] && return
		sleep 1
	done
	log "still alive after SIGTERM, sending SIGKILL:$alive"
	kill -KILL $alive 2>/dev/null
}

# --- 1. previous display using the same fcl --------------------------------
OLD=$(pgrep -f "^mu2e -c .*$(basename "$FCL")")
kill_pids "previous display" $OLD

# --- 2. stale dispatcher jobs ------------------------------------------------
child_info() { # prints "<port> <label>" from a dispatcher job's config, or nothing
	local cfg
	cfg=$(tr '\0' ' ' < "/proc/$1/cmdline" 2>/dev/null | awk '{print $3}')
	[ -r "$cfg" ] || return
	local outputs
	outputs=$(grep -o 'outputs:{.*} physics:' "$cfg" | head -1)
	local port label
	port=$(grep -o 'port:[0-9]*' <<<"$outputs" | head -1 | cut -d: -f2)
	label=$(grep -o 'unique_label:"[^"]*"' <<<"$outputs" | head -1 | cut -d'"' -f2)
	echo "$port $label"
}
connected() { # $1 pid, $2 port: true if pid has an ESTABLISHED socket to that port
	ss -tnp state established "( dport = :$2 )" 2>/dev/null | grep -q "pid=$1,"
}

find_stale() {
	local p info port label
	for p in $(ps -o pid= --ppid "$DISP_PID"); do
		info=$(child_info "$p")
		if [ -z "$info" ]; then
			echo "unknown $p" ; continue
		fi
		read -r port label <<<"$info"
		if [[ "$label" == "$LABEL"* ]]; then
			echo "ours $p $port $label"
		elif [ -n "$port" ] && ! connected "$p" "$port"; then
			echo "disconnected $p $port $label"
		fi
	done
}

STALE=()
FIRST=$(find_stale)
# A sender can be between reconnect attempts; only call it stale if it is
# still disconnected a few seconds later.
grep -q '^disconnected' <<<"$FIRST" && sleep 3
SECOND=$(find_stale)
while read -r kind p port label; do
	[ -z "$kind" ] && continue
	case $kind in
		ours) log "dispatcher job $p ($label, port $port): left over from a previous display"; STALE+=("$p") ;;
		disconnected)
			if grep -q "^disconnected $p " <<<"$SECOND"; then
				log "dispatcher job $p ($label, port $port): no receiver connected"; STALE+=("$p")
			fi ;;
		unknown) log "dispatcher job $p: config file gone, can't tell what it is; leaving it (kill by hand if stale)" ;;
	esac
done <<<"$FIRST"
kill_pids "stale dispatcher jobs" "${STALE[@]}"

{ [ $CLEAN_ONLY -eq 1 ] || [ $DRY_RUN -eq 1 ]; } && exit 0

# --- 3. start the display -----------------------------------------------------
mkdir -p "$LOGDIR"
LOGFILE=$(readlink -f "$LOGDIR")/event_display_online_$(date +%Y%m%d_%H%M%S).log
# ROOT reads .rootrc from the cwd. WebEve.DisableShow makes it print the URL
# instead of opening a browser; WebGui.HttpPort fixes the port.
write_rootrc() {
	cat > "$1/.rootrc" <<EOF
WebEve.DisableShow: 1
WebGui.HttpPort: $HTTP_PORT
EOF
}
if [ -n "$WORKDIR" ]; then
	mkdir -p "$WORKDIR" || exit 1
	RUNDIR=$(readlink -f "$WORKDIR")
	TMP_RUNDIR=0
	if [ -f "$RUNDIR/.rootrc" ]; then
		log "using existing $RUNDIR/.rootrc"
		p=$(grep -E '^\s*WebGui\.HttpPort:' "$RUNDIR/.rootrc" | awk '{print $2}' | tail -1)
		[ -n "$p" ] && HTTP_PORT=$p
	else
		log "creating $RUNDIR/.rootrc (HTTP port $HTTP_PORT)"
		write_rootrc "$RUNDIR"
	fi
else
	RUNDIR=$(mktemp -d "${TMPDIR:-/tmp}/EventDisplayOnline.XXXXXX") || exit 1
	TMP_RUNDIR=1
	write_rootrc "$RUNDIR"
fi
if ss -ltn "( sport = :$HTTP_PORT )" 2>/dev/null | grep -q LISTEN; then
	log "HTTP port $HTTP_PORT is already in use; pick another with -p (or in $RUNDIR/.rootrc)"
	[ $TMP_RUNDIR -eq 1 ] && rm -rf "$RUNDIR"
	exit 1
fi
log "starting display in $RUNDIR, log: $LOGFILE"
cd "$RUNDIR" || exit 1
env -u DISPLAY mu2e -c "$FCL" > "$LOGFILE" 2>&1 &
MU2E_PID=$!

cleanup() {
	trap - INT TERM HUP EXIT
	log "stopping display (pid $MU2E_PID)"
	kill -KILL "$MU2E_PID" 2>/dev/null
	[ $TMP_RUNDIR -eq 1 ] && cd / && rm -rf "$RUNDIR"
	sleep 1
	local p ours=()
	for p in $(ps -o pid= --ppid "$DISP_PID"); do
		[[ "$(child_info "$p" | awk '{print $2}')" == "$LABEL"* ]] && ours+=("$p")
	done
	kill_pids "our dispatcher job" "${ours[@]}"
	exit 0
}
trap cleanup INT TERM HUP EXIT

URL=""
for _ in $(seq 1 180); do
	kill -0 "$MU2E_PID" 2>/dev/null || break
	URL=$(grep -o 'EVE URL http://[^ ]*' "$LOGFILE" | head -1 | cut -d' ' -f3)
	[ -n "$URL" ] && break
	sleep 1
done
if ! kill -0 "$MU2E_PID" 2>/dev/null; then
	log "display exited during startup; last lines of $LOGFILE:"
	tail -20 "$LOGFILE"
	exit 1
fi
if [ -n "$URL" ]; then
	PORT=$(sed -E 's#.*:([0-9]+)/.*#\1#' <<<"$URL")
	log "display is up: $URL"
	log "from your machine: ssh -L $PORT:localhost:$PORT $(whoami)@$(hostname -f)  then open $URL"
else
	log "no EVE URL after 180 s, still waiting; see $LOGFILE"
fi
log "Ctrl-C to stop (also removes our job from the dispatcher)"
wait "$MU2E_PID"
log "display exited (status $?); last lines of $LOGFILE:"
tail -20 "$LOGFILE"
