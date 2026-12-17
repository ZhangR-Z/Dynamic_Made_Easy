"""Contracts only: no external galaxies or member database is registered."""
from typing import Protocol, Sequence, Mapping, Any


class PublishedMemberProvider(Protocol):
    def lookup(self, target: Mapping[str, Any]) -> Sequence[Mapping[str, Any]]:
        """Independent evidence with Gaia release + exact string ID + citation.

        This must not depend on passing the GC/dwarf spatial prefilter; a
        published peripheral member must remain visible as literature evidence.
        """
        ...


class ExternalGalaxyProvider(Protocol):
    def objects(self) -> Sequence[Mapping[str, Any]]:
        """Provide versioned, cited objects for a separately approved model.

        No M31/M33 provider participates in the fixed 166+71 snapshot.
        """
        ...
