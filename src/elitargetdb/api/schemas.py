"""Pydantic v2 request and response schemas for EliTargetDB REST API."""

from __future__ import annotations

from typing import Any, Literal

from pydantic import BaseModel, Field


class SequenceSearchRequest(BaseModel):
    sequence: str = Field(..., min_length=12, max_length=3500, description="Raw amino-acid sequence or FASTA string (max 3,000 aa).")
    scope: Literal["layer1", "layer2", "layer0_priority", "layer0_all"] = Field(
        default="layer1",
        description="Search scope: layer1 (112 validated), layer2 (1,191 crop orthologs), layer0_priority (16,316), or layer0_all (51,593).",
    )
    top_k: int = Field(default=20, ge=1, le=100)
    min_identity: float = Field(default=0.25, ge=0.05, le=1.0)


class SmilesSearchRequest(BaseModel):
    smiles: str = Field(..., min_length=3, max_length=1000, description="Query SMILES string.")
    top_k: int = Field(default=20, ge=1, le=100)
    min_similarity: float = Field(default=0.20, ge=0.05, le=1.0)


class SubmissionCreate(BaseModel):
    submitter_name: str = Field(..., min_length=2, max_length=120)
    submitter_email: str = Field(..., min_length=5, max_length=160, pattern=r"^[^@\s]+@[^@\s]+\.[^@\s]+$")
    institution: str | None = Field(default=None, max_length=200)
    target_gene: str = Field(..., min_length=1, max_length=80)
    target_species: str = Field(..., min_length=3, max_length=120)
    target_uniprot: str | None = Field(default=None, max_length=40)
    elicitor_name: str = Field(..., min_length=2, max_length=200)
    elicitor_smiles: str | None = Field(default=None, max_length=1000)
    assay_type: str = Field(..., min_length=2, max_length=160)
    metric_summary: str | None = Field(default=None, max_length=120)
    pmid_or_doi: str = Field(..., min_length=4, max_length=120)
    evidence_quote: str = Field(..., min_length=15, max_length=2000)
    notes: str | None = Field(default=None, max_length=1000)
    website: str | None = Field(default=None, max_length=200, description="Hidden anti-bot honeypot field (leave empty).")


class SubmissionResponse(BaseModel):
    submission_id: int
    status: str
    message: str


class PaginatedResponse(BaseModel):
    total: int
    page: int
    page_size: int
    total_pages: int
    items: list[dict[str, Any]]
