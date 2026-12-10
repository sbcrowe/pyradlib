import os
from dataclasses import dataclass
from typing import Self

import pydicom


@dataclass
class Plan:
    """Represents a treatment plan.

    Returns
    -------
    ds : pydicom.Dataset
        DICOM RTPLAN dataset.
    """

    ds: pydicom.Dataset

    def __post_init__(self) -> None:
        if self.ds.Modality != "RTPLAN":
            raise ValueError("'Dataset' object attribute 'Modality' is not 'RTPLAN'")

    @classmethod
    def from_dcm(cls, path: str | os.PathLike) -> Self:
        """Reads treatment plan from DICOM RTPLAN file.

        Parameters
        ----------
        path : str | os.PathLike
            Path to the DICOM RTPLAN file.

        Returns
        -------
        RadixactPlan
            The DICOM treatment plan wrapped in a helper class.
        """
        ds = pydicom.dcmread(path)
        if ds.Modality != "RTPLAN":
            raise ValueError("'Dataset' object attribute 'Modality' is not 'RTPLAN'")
        return cls(ds)
