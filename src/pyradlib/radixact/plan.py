"""Plan analysis module.

This module provides functionality for processing of general planning data from
Radixact treatments.
"""

import os
from dataclasses import dataclass
from functools import cached_property
from typing import Self

import numpy as np
import numpy.typing as npt
import polars as pl
import pydicom

from pyradlib.plan import Plan


@dataclass
class RadixactPlan(Plan):
    """Represents a Radixact treatment plan.

    Returns
    -------
    ds : pydicom.Dataset
        DICOM RTPLAN dataset.
    """

    ds: pydicom.Dataset

    def __post_init__(self) -> None:
        super().__post_init__()
        if not str(self.ds.BeamSequence[0].Manufacturer) == "TomoTherapy Incorporated":
            raise ValueError(
                f"Manufacturer is '{self.ds.BeamSequence[0].Manufacturer}'"
            )

    def __repr__(self) -> str:
        return f"RadixactPlan(SeriesInstanceUID={self.ds.SeriesInstanceUID})"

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

    @cached_property
    def summary(self) -> pl.DataFrame:
        """Produce summary of treatment plan parameters.

        Returns
        -------
        pl.DataFrame
            DataFrame containing treatment plan parameters.
        """
        result = {}
        result["urn"] = self.ds.PatientID
        # TODO Manage names that aren't in format SMITH^JOHN
        result["patient_name"] = str(self.ds.PatientName)
        result["physician_name"] = str(self.ds.OperatorsName)
        result["plan_name"] = self.ds.RTPlanName
        result["plan_date"] = self.ds.RTPlanDate
        result["plan_intent"] = self.ds.PlanIntent
        result["linear_accelerator"] = self.ds.BeamSequence[0].DeviceSerialNumber
        result["prescribed_dose"] = (
            float(self.ds.DoseReferenceSequence[0].TargetPrescriptionDose) * 100
        )
        result["number_of_fractions"] = int(
            self.ds.FractionGroupSequence[0].NumberOfFractionsPlanned
        )
        result["daily_dose"] = (
            float(self.ds.DoseReferenceSequence[0].TargetPrescriptionDose)
            * 100
            / int(self.ds.FractionGroupSequence[0].NumberOfFractionsPlanned)
        )
        result["beam_time"] = (
            float(
                self.ds.FractionGroupSequence[0].ReferencedBeamSequence[0].BeamMeterset
            )
            * 60
        )
        result["pitch"] = float(self.ds.BeamSequence[0][0x300D, 0x1060].value)
        result["field_width"] = float(
            self.ds.BeamSequence[0].BeamDescription.split(" ")[-1].replace("width=", "")
        )
        result["dynamic_jaw"] = float(
            self.ds.BeamSequence[0]
            .ControlPointSequence[1]
            .BeamLimitingDevicePositionSequence[1]
            .LeafJawPositions[0]
        ) != float(
            self.ds.BeamSequence[0]
            .ControlPointSequence[-1]
            .BeamLimitingDevicePositionSequence[1]
            .LeafJawPositions[0]
        )
        result["gantry_period"] = float(self.ds.BeamSequence[0][0x300D, 0x1040].value)
        result["couch_speed"] = float(self.ds.BeamSequence[0][0x300D, 0x1080].value)
        result["control_points"] = int(self.ds.BeamSequence[0].NumberOfControlPoints)
        result["isocentre_iec_x"] = float(
            self.ds.BeamSequence[0].ControlPointSequence[1].IsocenterPosition[0]
        )
        result["isocentre_iec_y"] = float(
            self.ds.BeamSequence[0].ControlPointSequence[-1].IsocenterPosition[2]
        )
        result["isocentre_iec_z"] = float(
            self.ds.BeamSequence[0].ControlPointSequence[1].IsocenterPosition[1]
        )
        result["couch_travel"] = float(
            self.ds.BeamSequence[0].ControlPointSequence[1].IsocenterPosition[2]
        ) - float(self.ds.BeamSequence[0].ControlPointSequence[-1].IsocenterPosition[2])
        return pl.DataFrame(result)

    def control_points(self) -> list[RadixactPlanControlPoint]:
        result: list[RadixactPlanControlPoint] = []
        total_meterset = float(
            self.ds.FractionGroupSequence[0].ReferencedBeamSequence[0].BeamMeterset
        )
        current_gantry_angle = 0.0
        current_isocenter = (0.0, 0.0, 0.0)
        current_jaw_positions = (-12.5, 12.5)
        current_leaf_open_times = np.zeros(64)
        previous_cumulative_meterset_weight = 0
        for control_point in self.ds.BeamSequence[0].ControlPointSequence:
            current_cumulative_meterset_weight = float(
                control_point.CumulativeMetersetWeight
            )
            current_meterset_weight = total_meterset * (
                current_cumulative_meterset_weight - previous_cumulative_meterset_weight
            )
            previous_cumulative_meterset_weight = current_cumulative_meterset_weight
            current_isocenter = tuple(
                [float(pos) for pos in control_point.IsocenterPosition]
            )
            current_gantry_angle = (
                float(control_point.GantryAngle) + (360.0 / 51.0)
            ) % 360.0
            for (
                beam_limiting_device_position
            ) in control_point.BeamLimitingDevicePositionSequence:
                device_type = str(
                    beam_limiting_device_position.RTBeamLimitingDeviceType
                ).upper()
                if device_type in ("ASYMY"):
                    current_jaw_positions = tuple(
                        [
                            float(pos)
                            for pos in beam_limiting_device_position.LeafJawPositions
                        ]
                    )
            if (0x300D, 0x10A7) in control_point:
                # NOTE this attribute is not present in all RTPLAN files
                current_leaf_open_times = np.array(
                    [
                        float(lot)
                        for lot in control_point[0x300D, 0x10A7]
                        .value.decode("utf-8")
                        .split("\\")
                    ]
                )
            if current_meterset_weight > 0:
                result.append(
                    RadixactPlanControlPoint(
                        current_meterset_weight,
                        current_isocenter,
                        current_gantry_angle,
                        current_jaw_positions,
                        current_leaf_open_times,
                    )
                )
        return result


@dataclass
class RadixactPlanControlPoint:
    """Represents a single projection of a Radixact delivery.

    Parameters
    ----------
    meterset_weight : float
        Number of monitor units delivered.
    isocenter_position : tuple[float, float, float]
        Position of the isocenter.
    gantry_angle : float
        Gantry angle at centre of projection.
    jaw_positions : tuple[float, float]
        Position of the jaws, projected to isocentre.
    leaf_open_times : npt.NDArray[np.float32]
        Fractional leaf open times.
    """

    meterset_weight: float
    isocenter_position: tuple[float, float, float]
    gantry_angle: float
    jaw_positions: tuple[float, float]
    leaf_open_times: npt.NDArray[np.float32]

    @property
    def jaw_width(self) -> float:
        return max(0.0, self.jaw_positions[1] - self.jaw_positions[0])

    @property
    def jaw_center(self) -> float:
        return 0.5 * self.jaw_positions[0] + self.jaw_positions[1]

    @property
    def total_fractional_leaf_open_times(self) -> float:
        return np.sum(self.leaf_open_times)
