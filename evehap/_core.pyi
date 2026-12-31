"""Types of the compiled module ``evehap._core`` (``crates/evehap-python``)."""

from collections.abc import Sequence

def version() -> str: ...
def rank(
    scored: Sequence[tuple[float, int, int, str]], tie_tolerance: float
) -> list[tuple[int, int]]: ...

class Scorer:
    def __new__(
        cls,
        tables: Sequence[tuple[str, int, Sequence[tuple[int, float, bool]]]],
        informative: int,
        tie_tolerance: float,
    ) -> Scorer: ...
    @property
    def expects_nothing(self) -> bool: ...
    def __len__(self) -> int: ...
    def score(
        self,
        carried: list[bool | None],
        in_sample: list[float | None],
        weight_sample_all: float,
        reference: tuple[float, int] | None = None,
    ) -> tuple[list[tuple[str, float]], bytes, bytes, bytes, bytes]: ...
