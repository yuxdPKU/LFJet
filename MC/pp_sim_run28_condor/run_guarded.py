#!/usr/bin/env python3
"""Run a bounded control command in an owned process group."""

import argparse
import os
import signal
import subprocess
import sys
import time


def interrupted(_signum, _frame):
    raise KeyboardInterrupt


def exists(process):
    process.poll()
    try:
        os.killpg(process.pid, 0)
        return True
    except ProcessLookupError:
        return False


def cleanup(process):
    for sig in (signal.SIGTERM, signal.SIGKILL):
        if not exists(process):
            return
        try:
            os.killpg(process.pid, sig)
        except ProcessLookupError:
            return
        until = time.monotonic() + 3
        while exists(process) and time.monotonic() < until:
            time.sleep(0.05)
    if exists(process):
        raise RuntimeError(f"Cleanup verification failed for process group {process.pid}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--timeout", type=float, required=True)
    parser.add_argument("command", nargs=argparse.REMAINDER)
    args = parser.parse_args()
    command = args.command[1:] if args.command[:1] == ["--"] else args.command
    if not command or args.timeout <= 0:
        parser.error("a positive timeout and a command are required")
    signals = (signal.SIGTERM, signal.SIGHUP, signal.SIGINT)
    for sig in signals:
        signal.signal(sig, interrupted)

    process = subprocess.Popen(command, start_new_session=True)
    try:
        status = process.wait(timeout=args.timeout)
    except subprocess.TimeoutExpired:
        status = 124
    except KeyboardInterrupt:
        status = 130
    finally:
        for sig in signals:
            signal.signal(sig, signal.SIG_IGN)
        cleanup(process)
    return status if status >= 0 else 128 - status


if __name__ == "__main__":
    sys.exit(main())
