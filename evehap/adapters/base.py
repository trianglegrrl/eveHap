"""Base adapter interface for eveHap."""

from abc import ABC, abstractmethod
from collections.abc import Iterator
from dataclasses import dataclass
from typing import TYPE_CHECKING, Any, Optional

if TYPE_CHECKING:
    from evehap.core.damage import DamageFilter
    from evehap.core.profile import AlleleProfile


@dataclass(frozen=True)
class SampleProfile:
    """One sample of an input file: its profile, or why it could not be read.

    Attributes:
        sample_id: The sample's id in the file
        profile: The sample's profile; None if it could not be read
        error: Why the sample could not be read; None if it was
        notes: Warnings about the file met while the sample was read, for stderr; the
            same note may come with every sample of the file
    """

    sample_id: str
    profile: Optional["AlleleProfile"] = None
    error: Optional[str] = None
    notes: tuple[str, ...] = ()


class InputAdapter(ABC):
    """Abstract base class for input format adapters.

    All adapters must implement this interface to convert their
    input format to an AlleleProfile.
    """

    @abstractmethod
    def can_handle(self, file_path: str) -> bool:
        """Check if this adapter can handle the given file.

        Args:
            file_path: Path to the input file

        Returns:
            True if this adapter can read the file
        """
        pass

    @abstractmethod
    def extract_profile(
        self,
        file_path: str,
        damage_filter: Optional["DamageFilter"] = None,
        **kwargs: Any,
    ) -> "AlleleProfile":
        """Extract AlleleProfile from input file.

        Args:
            file_path: Path to the input file
            damage_filter: Optional damage filter for ancient DNA
            **kwargs: Additional adapter-specific options

        Returns:
            AlleleProfile extracted from the file
        """
        pass

    def extract_profiles(
        self, file_path: str, damage_filter: Optional["DamageFilter"] = None
    ) -> Iterator[SampleProfile]:
        """Every sample of the file, in file order (TASKS.md B3).

        A format with one sample per file yields the one profile ``extract_profile``
        reads. Multi-sample formats yield a sample that cannot be read with its error,
        and go on with the others.

        Raises:
            Whatever ``extract_profile`` raises for a file that cannot be read at all
        """
        profile = self.extract_profile(file_path, damage_filter=damage_filter)
        yield SampleProfile(profile.sample_id, profile)

    def file_notes(self, file_path: str) -> list[str]:
        """Warnings about the file as a whole, for stderr: none unless a format has some
        (FASTA: records that look like fragments, TASKS.md B4)."""
        return []

    @property
    @abstractmethod
    def format_name(self) -> str:
        """Return the format name (e.g., 'BAM', 'VCF').

        Returns:
            Human-readable format name
        """
        pass
