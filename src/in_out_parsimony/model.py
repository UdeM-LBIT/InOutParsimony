from ast import literal_eval
from collections.abc import Set
from dataclasses import dataclass

from sowing import Node, traversal
from sowing.repr import newick


@dataclass(frozen=True, slots=True)
class Synteny:
    """Internal divergence node of a synteny tree."""

    # Unique identifier of the node
    name: str

    # Set of genes inside the node
    contents: Set[str] = frozenset()

    # Set of genes gained on the branch incoming to this node
    gained: Set[str] = frozenset()

    # Set of genes lost on the branch incoming to this node
    lost: Set[str] = frozenset()


def read_tree(data: str) -> Node[Synteny, None]:
    """Convert an input tree from Newick to a recursive data structure."""
    return traversal.map(
        lambda node, edge, *_: (
            Synteny(
                name=node.get("name", ""),
                contents=frozenset(literal_eval(node.get("contents", "set()"))),
            ),
            None,
        ),
        traversal.depth(newick.parse(data)),
    )
