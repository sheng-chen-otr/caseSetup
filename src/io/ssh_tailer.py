# Copyright (c) 2026 Zhi Sheng Chen
#
# Licensed under the PolyForm Noncommercial License 1.0.0 (the "License").
# You may not use this file except in compliance with the License. Any
# commercial use requires a separate commercial license from the copyright
# holder.
#
# You may obtain a copy of the License at:
#     https://polyformproject.org/licenses/noncommercial/1.0.0
#
# Or see the LICENSE file in the root of this repository.
#
# This software is provided "as is", without warranty of any kind, express or
# implied. See the License for the specific language governing permissions
# and limitations.

"""Direct SSH/SFTP cluster tailing & Slurm `squeue` monitor (strictly Qt-free).

Supports:
- `~/.ssh/config` host alias discovery
- Native OpenSSH `ControlMaster` multiplexed sockets (for 2FA/Duo session reuse)
- Optional `paramiko` key-based SFTP fallback for non-2FA clusters
- `squeue -u <user>` parsing (`PD`/`R`/`CG` states, elapsed time, working dir)
- Incremental byte-range tailing strictly ignoring `processor*`, `meshes/`, `EnSight*`
"""

from __future__ import annotations

from abc import ABC, abstractmethod
from dataclasses import dataclass
import os
from pathlib import Path, PurePosixPath
import re
import shlex
import stat
import subprocess
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple, Union

from .tail_source import (
    BaseTailSource,
    FileStat,
    TailChunk,
    is_ignored_dir_name,
    is_tailable_relative_path,
    normalize_rel_path,
)

DEFAULT_CONTROL_DIR = Path.home() / ".cache" / "caseSetup" / "ssh_ctl"
DEFAULT_CONTROL_PATH = str(DEFAULT_CONTROL_DIR / "%C")
SQUEUE_FORMAT = "%i|%j|%t|%M|%Z|%P|%D|%u"


class SSHTailError(RuntimeError):
    """Base error for SSH/SFTP cluster tailing and Slurm queries."""


class SSHDependencyError(SSHTailError):
    """Raised when an optional SSH dependency (e.g., `paramiko`) is unavailable."""


@dataclass(frozen=True)
class SSHHostEntry:
    """Single host alias parsed from `~/.ssh/config`."""

    alias: str
    hostname: str = ""
    user: str = ""
    port: int = 22
    identity_file: str = ""
    control_path: str = ""
    control_master: str = ""
    control_persist: str = ""


@dataclass(frozen=True)
class SlurmJob:
    """Single Slurm job row parsed from `squeue`."""

    job_id: str
    name: str
    state: str
    elapsed: str
    work_dir: str
    partition: str = ""
    nodes: str = ""
    user: str = ""


def parse_ssh_config(config_path: Optional[Union[str, Path]] = None) -> List[SSHHostEntry]:
    """Parse `~/.ssh/config` into concrete `SSHHostEntry` host aliases."""
    path = Path(config_path) if config_path is not None else Path.home() / ".ssh" / "config"
    if not path.is_file():
        return []

    raw_blocks: List[Tuple[List[str], Dict[str, str]]] = []
    current_aliases: List[str] = []
    current_opts: Dict[str, str] = {}

    for raw_line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        line = raw_line.strip()
        if not line or line.startswith("#"):
            continue
        # Strip inline comments unless quoted
        if " #" in line:
            line = line.split(" #", 1)[0].strip()

        parts = re.split(r"[\s=]+", line, maxsplit=1)
        if len(parts) < 2:
            continue
        key, val = parts[0].lower(), parts[1].strip()
        if key == "host":
            if current_aliases:
                raw_blocks.append((current_aliases, current_opts))
            current_aliases = [tok for tok in val.split() if tok]
            current_opts = {}
        elif current_aliases and key not in current_opts:
            current_opts[key] = val.strip("\"'")

    if current_aliases:
        raw_blocks.append((current_aliases, current_opts))

    entries: List[SSHHostEntry] = []
    seen: set[str] = set()
    for aliases, opts in raw_blocks:
        for alias in aliases:
            if any(ch in alias for ch in ("*", "?", "!")):
                continue
            if alias in seen:
                continue
            seen.add(alias)
            port_str = opts.get("port", "22")
            try:
                port = int(port_str)
            except ValueError:
                port = 22
            entries.append(
                SSHHostEntry(
                    alias=alias,
                    hostname=opts.get("hostname", ""),
                    user=opts.get("user", ""),
                    port=port,
                    identity_file=opts.get("identityfile", ""),
                    control_path=opts.get("controlpath", ""),
                    control_master=opts.get("controlmaster", ""),
                    control_persist=opts.get("controlpersist", ""),
                )
            )
    return entries


def build_squeue_command(user: Optional[str] = None) -> str:
    """Build a machine-parseable `squeue` command for the given user (or `$USER`)."""
    fmt = shlex.quote(SQUEUE_FORMAT)
    clean_user = (user or "").strip()
    if clean_user:
        return f"squeue -h -o {fmt} -u {shlex.quote(clean_user)}"
    return f'squeue -h -o {fmt} -u "$USER"'


def parse_squeue_output(stdout: str) -> List[SlurmJob]:
    """Parse pipe-delimited or standard tabular `squeue` output into `SlurmJob` rows."""
    jobs: List[SlurmJob] = []
    for raw_line in stdout.splitlines():
        line = raw_line.strip()
        if not line:
            continue
        if "|" in line:
            parts = line.split("|")
            if len(parts) >= 5:
                job_id = parts[0].strip()
                if not job_id or job_id.upper() == "JOBID":
                    continue
                jobs.append(
                    SlurmJob(
                        job_id=job_id,
                        name=parts[1].strip(),
                        state=parts[2].strip(),
                        elapsed=parts[3].strip(),
                        work_dir=parts[4].strip(),
                        partition=parts[5].strip() if len(parts) > 5 else "",
                        nodes=parts[6].strip() if len(parts) > 6 else "",
                        user=parts[7].strip() if len(parts) > 7 else "",
                    )
                )
            continue

        # Fallback: standard whitespace-separated `squeue` output
        tokens = line.split()
        if len(tokens) < 5 or tokens[0].upper() == "JOBID":
            continue
        # Detect common `JOBID PARTITION NAME USER ST TIME NODES WORK_DIR` or `JOBID NAME ST TIME WORK_DIR`
        if len(tokens) >= 8 and tokens[4] in {"PD", "R", "CG", "CD", "CA", "F", "TO", "S"}:
            jobs.append(
                SlurmJob(
                    job_id=tokens[0],
                    partition=tokens[1],
                    name=tokens[2],
                    user=tokens[3],
                    state=tokens[4],
                    elapsed=tokens[5],
                    nodes=tokens[6],
                    work_dir=" ".join(tokens[7:]),
                )
            )
        else:
            jobs.append(
                SlurmJob(
                    job_id=tokens[0],
                    name=tokens[1],
                    state=tokens[2],
                    elapsed=tokens[3],
                    work_dir=" ".join(tokens[4:]),
                )
            )
    return jobs


class BaseSSHTransport(ABC):
    """Abstract SSH transport used by `SSHTailSource` and `query_squeue`."""

    @abstractmethod
    def run_command(self, remote_cmd: str, timeout: float = 15.0) -> str:
        """Execute a remote shell command and return decoded stdout."""

    @abstractmethod
    def list_remote_files(self, remote_case_dir: str) -> List[FileStat]:
        """List tailable files under `remote_case_dir`, pruning heavy directories."""

    @abstractmethod
    def read_remote_range(
        self,
        remote_path: str,
        offset: int,
        max_bytes: Optional[int] = None,
    ) -> bytes:
        """Read bytes from `remote_path` starting at `offset`."""

    @abstractmethod
    def file_size(self, remote_path: str) -> int:
        """Return current byte size of `remote_path` (or 0 if absent)."""

    def close(self) -> None:
        """Release underlying transport resources."""


class SSHControlMasterTransport(BaseSSHTransport):
    """Native OpenSSH transport supporting `~/.ssh/config` aliases and `ControlMaster`."""

    def __init__(
        self,
        host: str,
        *,
        user: Optional[str] = None,
        port: Optional[int] = None,
        identity_file: Optional[str] = None,
        control_path: Optional[str] = None,
        ssh_binary: str = "ssh",
        runner: Optional[Callable[..., subprocess.CompletedProcess[bytes]]] = None,
    ) -> None:
        self.host = host.strip()
        if not self.host:
            raise ValueError("SSH host must not be empty")
        self.user = user.strip() if user else None
        self.port = port
        self.identity_file = identity_file.strip() if identity_file else None
        self.control_path = control_path or DEFAULT_CONTROL_PATH
        self.ssh_binary = ssh_binary
        self._runner = runner or subprocess.run

        if self.control_path == DEFAULT_CONTROL_PATH:
            try:
                DEFAULT_CONTROL_DIR.mkdir(parents=True, exist_ok=True)
                if os.name == "posix":
                    os.chmod(DEFAULT_CONTROL_DIR, 0o700)
            except OSError:
                pass

    def _target(self) -> str:
        return f"{self.user}@{self.host}" if self.user else self.host

    def _base_ssh_args(self) -> List[str]:
        args = [
            self.ssh_binary,
            "-o",
            "BatchMode=yes",
            "-o",
            "ControlMaster=auto",
            "-o",
            f"ControlPath={self.control_path}",
            "-o",
            "ControlPersist=10m",
        ]
        if self.port is not None:
            args.extend(["-p", str(self.port)])
        if self.identity_file:
            args.extend(["-i", self.identity_file])
        return args

    def check_control_socket(self, timeout: float = 5.0) -> bool:
        """Return True if an active OpenSSH `ControlMaster` socket exists for `host`."""
        cmd = [
            self.ssh_binary,
            "-O",
            "check",
            "-o",
            f"ControlPath={self.control_path}",
            self._target(),
        ]
        try:
            proc = self._runner(cmd, capture_output=True, timeout=timeout, check=False)
            return proc.returncode == 0
        except OSError:
            return False

    def _exec_bytes(self, remote_cmd: str, timeout: float = 15.0) -> bytes:
        cmd = [*self._base_ssh_args(), self._target(), remote_cmd]
        try:
            proc = self._runner(cmd, capture_output=True, timeout=timeout, check=False)
        except OSError as exc:
            raise SSHTailError(f"Failed to invoke {self.ssh_binary}: {exc}") from exc
        if proc.returncode != 0:
            stderr_text = proc.stderr.decode("utf-8", errors="replace").strip()
            raise SSHTailError(
                f"SSH command failed on {self._target()} (exit {proc.returncode}): {stderr_text or remote_cmd}"
            )
        return proc.stdout

    def run_command(self, remote_cmd: str, timeout: float = 15.0) -> str:
        return self._exec_bytes(remote_cmd, timeout=timeout).decode("utf-8", errors="replace")

    def list_remote_files(self, remote_case_dir: str) -> List[FileStat]:
        q_root = shlex.quote(remote_case_dir.rstrip("/") or "/")
        # Prune heavy OpenFOAM directories on the remote host before printing stats
        remote_cmd = (
            f"cd {q_root} && "
            "find . "
            "\\( -type d \\( -iname 'processor*' -o -iname 'ensight*' -o -iname 'meshes' "
            "-o -iname 'vtk' -o -iname 'images' -o -iname 'meshimages' "
            "-o -iname 'movies' -o -iname 'meshmovies' -o -iname 'trisurface' \\) -prune \\) "
            "-o -type f -printf '%s\\t%T@\\t%P\\n'"
        )
        stdout = self.run_command(remote_cmd, timeout=20.0)
        stats: List[FileStat] = []
        for line in stdout.splitlines():
            parts = line.split("\t", 2)
            if len(parts) != 3:
                continue
            size_str, mtime_str, rel_raw = parts
            rel = normalize_rel_path(rel_raw)
            if not is_tailable_relative_path(rel):
                continue
            try:
                size = int(size_str)
                mtime = float(mtime_str)
            except ValueError:
                continue
            stats.append(FileStat(rel_path=rel, size=size, mtime=mtime))
        stats.sort(key=lambda item: item.rel_path)
        return stats

    def file_size(self, remote_path: str) -> int:
        q_path = shlex.quote(remote_path)
        out = self.run_command(f"wc -c < {q_path}").strip()
        try:
            return int(out)
        except ValueError:
            return 0

    def read_remote_range(
        self,
        remote_path: str,
        offset: int,
        max_bytes: Optional[int] = None,
    ) -> bytes:
        q_path = shlex.quote(remote_path)
        start_1_based = max(1, int(offset) + 1)
        cmd = f"tail -c +{start_1_based} {q_path}"
        if max_bytes is not None:
            cmd = f"{cmd} | head -c {max(0, int(max_bytes))}"
        return self._exec_bytes(cmd, timeout=20.0)


class ParamikoTransport(BaseSSHTransport):
    """Key-based SFTP fallback transport using `paramiko` (lazy-imported)."""

    def __init__(
        self,
        host: str,
        *,
        user: Optional[str] = None,
        port: Optional[int] = None,
        identity_file: Optional[str] = None,
        ssh_config_path: Optional[Union[str, Path]] = None,
        client: Any = None,
        sftp: Any = None,
    ) -> None:
        self.host = host.strip()
        if not self.host:
            raise ValueError("SSH host must not be empty")
        self.user = user
        self.port = port
        self.identity_file = identity_file
        self.ssh_config_path = ssh_config_path
        self._client = client
        self._sftp = sftp
        self._owns_client = client is None

    def _ensure_connected(self) -> Tuple[Any, Any]:
        if self._client is not None and self._sftp is not None:
            return self._client, self._sftp
        if self._client is not None and self._sftp is None:
            self._sftp = self._client.open_sftp()
            return self._client, self._sftp

        try:
            import paramiko  # type: ignore
        except ImportError as exc:
            raise SSHDependencyError(
                "paramiko is required for key-based SFTP fallback when OpenSSH ControlMaster is not used."
            ) from exc

        cfg_path = (
            Path(self.ssh_config_path)
            if self.ssh_config_path is not None
            else Path.home() / ".ssh" / "config"
        )
        hostname = self.host
        resolved_user = self.user
        resolved_port = self.port or 22
        key_filename: Optional[Union[str, List[str]]] = self.identity_file

        if cfg_path.is_file():
            ssh_cfg = paramiko.SSHConfig()
            with open(cfg_path, "r", encoding="utf-8", errors="replace") as fh:
                ssh_cfg.parse(fh)
            looked = ssh_cfg.lookup(self.host)
            hostname = looked.get("hostname", hostname)
            resolved_user = resolved_user or looked.get("user")
            if self.port is None and "port" in looked:
                try:
                    resolved_port = int(looked["port"])
                except ValueError:
                    pass
            if key_filename is None and "identityfile" in looked:
                key_filename = looked["identityfile"]

        client = paramiko.SSHClient()
        client.load_system_host_keys()
        client.set_missing_host_key_policy(paramiko.AutoAddPolicy())
        client.connect(
            hostname=hostname,
            port=resolved_port,
            username=resolved_user,
            key_filename=key_filename,
            look_for_keys=True,
            allow_agent=True,
            timeout=15.0,
        )
        self._client = client
        self._sftp = client.open_sftp()
        return self._client, self._sftp

    def run_command(self, remote_cmd: str, timeout: float = 15.0) -> str:
        client, _ = self._ensure_connected()
        _stdin, stdout, stderr = client.exec_command(remote_cmd, timeout=timeout)
        exit_status = stdout.channel.recv_exit_status()
        out_bytes = stdout.read()
        if exit_status != 0:
            err_text = stderr.read().decode("utf-8", errors="replace").strip()
            raise SSHTailError(f"Paramiko command failed (exit {exit_status}): {err_text or remote_cmd}")
        return out_bytes.decode("utf-8", errors="replace")

    def list_remote_files(self, remote_case_dir: str) -> List[FileStat]:
        _, sftp = self._ensure_connected()
        root_posix = remote_case_dir.rstrip("/") or "/"
        stats: List[FileStat] = []

        def _walk(cur_remote: str, cur_rel: str) -> None:
            for attr in sftp.listdir_attr(cur_remote):
                name = attr.filename
                if name in (".", ".."):
                    continue
                next_rel = f"{cur_rel}/{name}" if cur_rel else name
                if stat.S_ISDIR(attr.st_mode or 0):
                    if is_ignored_dir_name(name):
                        continue
                    _walk(f"{cur_remote}/{name}", next_rel)
                else:
                    norm = normalize_rel_path(next_rel)
                    if is_tailable_relative_path(norm):
                        stats.append(
                            FileStat(
                                rel_path=norm,
                                size=int(attr.st_size or 0),
                                mtime=float(attr.st_mtime or 0.0),
                            )
                        )

        _walk(root_posix, "")
        stats.sort(key=lambda item: item.rel_path)
        return stats

    def file_size(self, remote_path: str) -> int:
        _, sftp = self._ensure_connected()
        try:
            return int(sftp.stat(remote_path).st_size or 0)
        except OSError:
            return 0

    def read_remote_range(
        self,
        remote_path: str,
        offset: int,
        max_bytes: Optional[int] = None,
    ) -> bytes:
        _, sftp = self._ensure_connected()
        with sftp.open(remote_path, "rb") as fh:
            if offset > 0:
                fh.seek(offset)
            return fh.read() if max_bytes is None else fh.read(max(0, int(max_bytes)))

    def close(self) -> None:
        if self._sftp is not None:
            try:
                self._sftp.close()
            except Exception:
                pass
            self._sftp = None
        if self._client is not None and self._owns_client:
            try:
                self._client.close()
            except Exception:
                pass
            self._client = None


def create_ssh_transport(
    host: str,
    *,
    backend: str = "auto",
    user: Optional[str] = None,
    port: Optional[int] = None,
    identity_file: Optional[str] = None,
    control_path: Optional[str] = None,
    ssh_config_path: Optional[Union[str, Path]] = None,
) -> BaseSSHTransport:
    """Create either an OpenSSH `ControlMaster` or `paramiko` SFTP transport."""
    mode = backend.strip().lower()
    if mode in ("auto", "openssh", "controlmaster"):
        return SSHControlMasterTransport(
            host,
            user=user,
            port=port,
            identity_file=identity_file,
            control_path=control_path,
        )
    if mode == "paramiko":
        return ParamikoTransport(
            host,
            user=user,
            port=port,
            identity_file=identity_file,
            ssh_config_path=ssh_config_path,
        )
    raise ValueError(f"Unsupported SSH backend {backend!r}; expected 'auto', 'openssh', or 'paramiko'.")


class SSHTailSource(BaseTailSource):
    """`BaseTailSource` reading incremental byte ranges from a remote cluster case."""

    def __init__(
        self,
        host: str,
        remote_case_dir: str,
        *,
        backend: str = "auto",
        user: Optional[str] = None,
        port: Optional[int] = None,
        identity_file: Optional[str] = None,
        control_path: Optional[str] = None,
        ssh_config_path: Optional[Union[str, Path]] = None,
        transport: Optional[BaseSSHTransport] = None,
    ) -> None:
        self.host = host
        self.remote_case_dir = str(PurePosixPath(remote_case_dir.rstrip("/") or "/"))
        self.transport: BaseSSHTransport = transport or create_ssh_transport(
            host,
            backend=backend,
            user=user,
            port=port,
            identity_file=identity_file,
            control_path=control_path,
            ssh_config_path=ssh_config_path,
        )

    def _remote_path(self, rel_path: str) -> str:
        norm = normalize_rel_path(rel_path)
        return f"{self.remote_case_dir.rstrip('/')}/{norm}"

    def list_tailable_files(self) -> List[FileStat]:
        return self.transport.list_remote_files(self.remote_case_dir)

    def read_range(
        self,
        rel_path: str,
        offset: int,
        max_bytes: Optional[int] = None,
    ) -> TailChunk:
        norm = normalize_rel_path(rel_path)
        rpath = self._remote_path(norm)
        current_size = self.transport.file_size(rpath)
        start_offset = max(0, int(offset))
        truncated = False
        if current_size < start_offset:
            truncated = True
            start_offset = 0

        if current_size == start_offset:
            return TailChunk(
                rel_path=norm,
                offset=start_offset,
                data=b"",
                new_offset=start_offset,
                truncated=truncated,
            )

        data = self.transport.read_remote_range(rpath, start_offset, max_bytes=max_bytes)
        return TailChunk(
            rel_path=norm,
            offset=start_offset,
            data=data,
            new_offset=start_offset + len(data),
            truncated=truncated,
        )

    def close(self) -> None:
        self.transport.close()


def query_squeue(
    transport_or_source: Union[BaseSSHTransport, SSHTailSource],
    user: Optional[str] = None,
    timeout: float = 15.0,
) -> List[SlurmJob]:
    """Query `squeue -u <user>` over an SSH transport and return parsed `SlurmJob` rows."""
    transport = (
        transport_or_source.transport
        if isinstance(transport_or_source, SSHTailSource)
        else transport_or_source
    )
    stdout = transport.run_command(build_squeue_command(user), timeout=timeout)
    return parse_squeue_output(stdout)
