"""Optional graph-oriented interface for enhancement integrations.

The established ``hyphae.agents.base.Agent`` contract remains the execution
authority. This ABC avoids a risky wholesale refactor while offering a small
adapter contract for new graph-producing agents.
"""
from __future__ import annotations
from abc import ABC, abstractmethod
from typing import Any

class BGCAgent(ABC):
    @abstractmethod
    def preconditions(self, knowledge_graph: dict[str, Any]) -> bool: ...
    @abstractmethod
    def run(self, input_data: Any, knowledge_graph: dict[str, Any]) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]: ...
    def priority(self) -> int: return 5

