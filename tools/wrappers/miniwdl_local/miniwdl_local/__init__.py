"""Runs a miniwdl task command on the host, with no container.

miniwdl needs a container backend; this one is the SubprocessBase of its own CLI backends with
the container left out. Install into the miniwdl venv, then run with a config that has
`[scheduler] container_backend = local` and `[task_runtime] defaults = {"docker": "local"}`.
"""

import logging
from contextlib import ExitStack
from typing import List

from WDL.runtime.backend.cli_subprocess import SubprocessBase


class LocalContainer(SubprocessBase):
    @classmethod
    def global_init(cls, cfg, logger):
        logger.notice("local (no container) backend initialized")

    def __init__(self, *a, **k):
        super().__init__(*a, **k)
        self.container_dir = self.host_dir

    @property
    def cli_name(self):
        return "local"

    @property
    def cli_exe(self):
        return ["true"]

    def _pull(self, logger, cleanup):
        return "local"

    def _run_invocation(
        self, logger: logging.Logger, cleanup: ExitStack, image: str
    ) -> List[str]:
        return ["/bin/sh", "-c", 'cd "$0/work" && exec "$@"', self.host_dir]

    def _run(self, logger, terminating, command):
        self.copy_input_files(logger)
        return super()._run(logger, terminating, command)
