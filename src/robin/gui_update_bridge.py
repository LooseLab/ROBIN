"""Small, NiceGUI-free bridge for worker-originated GUI updates.

Analysis workers may need to publish an update, but importing the GUI launcher
would pull NiceGUI and the whole web application into every worker process.
The driver configures the sender when the GUI is available; other processes
simply drop updates and rely on the workflow coordinator's notification queue.
"""

from __future__ import annotations

from enum import Enum
from typing import Any, Callable, Dict, Optional


class UpdateType(Enum):
    """Types of updates that can be sent to the GUI."""

    WORKFLOW_STATUS = "workflow_status"
    JOB_UPDATE = "job_update"
    QUEUE_UPDATE = "queue_update"
    LOG_MESSAGE = "log_message"
    PROGRESS_UPDATE = "progress_update"
    ERROR_UPDATE = "error_update"
    SAMPLES_UPDATE = "samples_update"
    WARNING_NOTIFICATION = "warning_notification"


_sender: Optional[Callable[[UpdateType, Dict[str, Any], int], Any]] = None


def configure_gui_update_sender(
    sender: Optional[Callable[[UpdateType, Dict[str, Any], int], Any]],
) -> None:
    """Configure the process-local GUI sender used by analysis code."""
    global _sender
    _sender = sender


def send_gui_update(
    update_type: UpdateType,
    data: Dict[str, Any],
    priority: int = 0,
) -> None:
    """Send an update when configured; otherwise remain worker-safe and quiet."""
    if _sender is None:
        return
    try:
        _sender(update_type, data, priority)
    except Exception:
        # GUI updates are advisory and must never fail analysis work.
        return
