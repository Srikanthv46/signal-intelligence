#!/bin/sh
# Cached radioconda FFmpeg 7.1 (no install): run with all cached package libs on the fallback path.
P=/Users/srikanth/radioconda/pkgs/ffmpeg-7.1.0-gpl_h7c3f5a8_110
LP=$(ls -d /Users/srikanth/radioconda/pkgs/*/lib 2>/dev/null | tr '\n' ':')
DYLD_FALLBACK_LIBRARY_PATH=$P/lib:/Users/srikanth/radioconda/lib:$LP exec $P/bin/ffmpeg -hide_banner "$@"
