"""Timing analysis module.

This module provides functionality for processing of telemetry timing data from
Radixact treatments.
"""

import os
from dataclasses import dataclass
from functools import cached_property
from typing import Self

import numpy as np
import numpy.typing as npt
import polars as pl


@dataclass
class RadixactTiming:
    """Represents telemetry timing data for a Radixact treatment, i.e., the initial
    and final timestamps and projections for delivery fragments.

    Parameters
    ----------
    df : pl.DataFrame
        DataFrame containing telemetry timing data.
    """

    df: pl.DataFrame

    def __post_init__(self) -> None:
        self.df = self.df.fill_nan(None)

    def __len__(self) -> int:
        return len(self.df)

    def __repr__(self) -> str:
        return self.df.__repr__()

    @classmethod
    def from_csv(cls, path: str | os.PathLike) -> Self:
        """Reads telemetry timing from a CSV file.

        Parameters
        ----------
        path : str | os.PathLike
            Path to the CSV file.

        Returns
        -------
        RadixactTiming
            The timing data as a DataFrame encapsulated with helper functions.
        """
        data = pl.read_csv(path, try_parse_dates=True)
        return cls(data)

    @classmethod
    def from_dat(cls, path: str | os.PathLike) -> Self:
        """Reads telemetry timing from a dat file.

        Parameters
        ----------
        path : str | os.PathLike
            Path to the dat file.

        Returns
        -------
        RadixactTiming
            The timing data as a DataFrame encapsulated with helper functions.
        """
        with open(path) as timing_path_text_file:
            timing_text = timing_path_text_file.read()
        timing_text = timing_text.split("\n")
        # TODO Need to implement support for n > 1 data sets
        timestamps = []
        taus = []
        for n in range(int(timing_text[1])):
            # check for empty record
            if len(timing_text[3 + n * 9]) > 0:
                timing_timestamps = np.array(
                    [
                        x * 1000000 + y
                        for x, y in zip(
                            list(map(int, timing_text[3 + n * 9].split(","))),
                            list(map(int, timing_text[4 + n * 9].split(","))),
                        )
                        if x > 0
                    ]
                )
                timing_start_taus = np.array(
                    [
                        x
                        for x in list(map(float, timing_text[5 + n * 9].split(",")))
                        if x > 0
                    ]
                )
                timing_end_taus = np.array(
                    [
                        x
                        for x in list(map(float, timing_text[6 + n * 9].split(",")))
                        if x > 0
                    ]
                )
                timing_intervals = np.array(
                    [
                        x
                        for x in list(map(float, timing_text[7 + n * 9].split(",")))
                        if x > 0
                    ]
                )
                for timestamp, start_tau, end_tau, interval in zip(
                    timing_timestamps,
                    timing_start_taus,
                    timing_end_taus,
                    timing_intervals,
                ):
                    timestamps.append(timestamp)
                    timestamps.append(
                        timestamp + int((end_tau - start_tau) * interval * 1000000)
                    )
                    taus.append(start_tau)
                    taus.append(end_tau)
        data = pl.DataFrame({"tau": taus, "timestamp": timestamps})
        data = data.with_columns(
            pl.from_epoch("timestamp", time_unit="us").alias("datetime")
        )
        return cls(data)

    @classmethod
    def from_parquet(cls, path: str | os.PathLike) -> Self:
        """Reads telemetry timing from a Parquet file.

        Parameters
        ----------
        path : str | os.PathLike
            Path to the Parquet file.

        Returns
        -------
        RadixactTiming
            The timing data as a DataFrame encapsulated with helper functions.
        """
        data = pl.read_parquet(path)
        return cls(data)

    @classmethod
    def from_path(cls, path: str | os.PathLike) -> Self:
        """Reads telemetry timing from a file, attempting to identify the file
        format by the path extension.

        Parameters
        ----------
        path : str | os.PathLike
            Path to the file.

        Returns
        -------
        RadixactTiming
            The timing data as a DataFrame encapsulated with helper functions.
        """
        if path.endswith(".cdms"):
            return cls.from_dat(path)
        elif path.endswith(".csv"):
            return cls.from_csv(path)
        elif path.endswith(".dat"):
            return cls.from_dat(path)
        elif path.endswith(".parquet"):
            return cls.from_parquet(path)
        else:
            raise ValueError(
                f"Unsupported extension for RadixactTiming: {path.split('.')[-1]}"
            )

    @classmethod
    def from_patient_timings(cls, timings: list[RadixactTiming]) -> Self:
        """Combines telemetry timing data from multiple patient datasets.

        Parameters
        ----------
        timings : list[RadixactTiming]
            The patient timings to be combined.

        Returns
        -------
        RadixactTiming
            The timing data as a DataFrame encapsulated with helper functions.
        """
        result = pl.concat(
            [
                timing.df.with_columns(patient_index=pl.lit(key))
                for key, timing in enumerate(timings)
                if timing is not None
            ]
        ).select([pl.col("patient_index"), pl.all().exclude("patient_index")])
        return RadixactTiming(result)

    @classmethod
    def from_session_timings(cls, timings: list[RadixactTiming]) -> Self:
        """Combines telemetry timing data from multiple sessions, typically all
        telemetry timings for a patient dataset.

        Parameters
        ----------
        timings : list[RadixactTiming]
            The session timings to be combined.

        Returns
        -------
        RadixactTiming
            The timing data as a DataFrame encapsulated with helper functions.
        """
        result = pl.concat(
            [
                timing.df.with_columns(session_index=pl.lit(key))
                for key, timing in enumerate(timings)
                if timing is not None
            ]
        ).select([pl.col("session_index"), pl.all().exclude("session_index")])
        return RadixactTiming(result)

    @cached_property
    def metrics(self) -> pl.DataFrame:
        """Calculates delivery timing metrics, describing treatment start, and total,
        beam, and interrupt durations.

        Returns
        -------
        pl.DataFrame
            The calculated timing metrics.
        """
        partition_cols = [
            col for col in ["patient_index", "session_index"] if col in self.df
        ]
        if len(partition_cols) > 0:
            dfs = self.df.partition_by(partition_cols)
        else:
            dfs = [self.df]
        results = []
        for df in dfs:
            result = {}
            if "patient_index" in df:
                result["patient_index"] = df.get_column("patient_index").first()
            if "session_index" in df:
                result["session_index"] = df.get_column("session_index").first()
            timestamps = df["timestamp"].to_numpy()
            result["delivery_duration"] = (timestamps[-1] - timestamps[0]) / 1000000
            paired_timestamps = timestamps.reshape(-1, 2)
            result["beam_on_duration"] = (
                np.sum(paired_timestamps[:, 1] - paired_timestamps[:, 0]) / 1000000
            )
            result["interrupt_duration"] = (
                result["delivery_duration"] - result["beam_on_duration"]
            )
            results.append(result)
        return pl.DataFrame(results)

    def start_stop_datetimes(self) -> npt.ArrayLike:
        """Return a structured 2D array with beam start and stop datetimes.

        Returns
        -------
        npt.ArrayLike
            2D array of beam start and stop datetimes.
        """
        return self.df["datetime"].to_numpy().reshape(-1, 2)

    def start_stop_timestamps(self) -> npt.ArrayLike:
        """Return a structured 2D array with beam start and stop timestamps.

        Returns
        -------
        npt.ArrayLike
            2D array of beam start and stop timestamps, in μs.
        """
        return self.df["timestamp"].to_numpy().reshape(-1, 2)

    def to_csv(self, path: str | os.PathLike) -> None:
        """Writes timing dataframe to CSV file.

        Parameters
        ----------
        path : str | os.PathLike
            Path for CSV file to be written.
        """
        self.df.write_csv(path)

    def to_parquet(self, path: str | os.PathLike) -> None:
        """Writes timing dataframe to Parquet file.

        Parameters
        ----------
        path : str | os.PathLike
            Path for the Parquet file to be written.
        """
        self.df.write_parquet(path)

    def to_path(self, path: str | os.PathLike) -> None:
        """Writes timing dataframe to file. Type of file identified by extension.

        Parameters
        ----------
        path : str | os.PathLike
            Path of the file to be written.
        """
        if path.endswith(".csv"):
            self.to_csv(path)
        elif path.endswith(".parquet"):
            self.to_parquet(path)
        else:
            raise ValueError(
                f"Unsupported extension for RadixactTiming: {path.split('.')[-1]}"
            )
