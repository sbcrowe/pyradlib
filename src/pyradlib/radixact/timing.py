"""Timing analysis module.

This module provides functionality for processing of telemetry timing data from
Radixact treatments.
"""

# authorship information
__author__ = "Scott Crowe"
__email__ = "sb.crowe@gmail.com"
__credits__ = []
__license__ = "GPL3"

# import required code
import os
from functools import cached_property

import numpy as np
import numpy.typing as npt
import polars as pl


class RadixactTiming:
    # region Constructors
    def __init__(self, df: pl.DataFrame) -> RadixactTiming:
        """Initialises an object corresponding to telemetry timing.

        Parameters
        ----------
        df : DataFrame
            DataFrame containing telemetry timing data.

        Returns
        -------
        RadixactTiming
            The timing data as a DataFrame encapsulated with helper functions.
        """
        self._df = df.fill_nan(None)

    def from_csv(cls, path: str | os.PathLike) -> RadixactTiming:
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
    def from_dat(cls, path: str | os.PathLike) -> RadixactTiming:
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
    def from_parquet(cls, path: str | os.PathLike) -> RadixactTiming:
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
    def from_path(cls, path: str | os.PathLike) -> RadixactTiming:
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
    def from_session_timings(cls, timings: list[RadixactTiming]) -> RadixactTiming:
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
                timing._df.with_columns(session_index=pl.lit(key))
                for key, timing in enumerate(timings)
            ]
        ).select([pl.col("session_index"), pl.all().exclude("session_index")])
        return RadixactTiming(result)

    # endregion

    # region Magic methods

    def __len__(self) -> int:
        """Returns number of beam start and stop datetimes.

        Returns
        -------
        int
            Number of beam start and stop datetimes.
        """
        return len(self._df)

    def __repr__(self) -> str:
        """Returns an unambigious string representation of the object.

        Returns
        -------
        str
            Representation of the object.
        """
        return self._df.__repr__()

    # endregion

    # region Properties

    @cached_property
    def metrics(self) -> pl.DataFrame:
        """Calculates delivery timing metrics, describing treatment start, and total,
        beam, and interrupt durations.

        Returns
        -------
        pl.DataFrame
            The calculated timing metrics.
        """
        result = {}
        result["start_datetime"] = self._df.get_column("datetime").first()
        timestamps = self._df["timestamp"].to_numpy()
        result["total_duration"] = (timestamps[-1] - timestamps[0]) / 1000000
        paired_timestamps = timestamps.reshape(int(len(timestamps) / 2), 2)
        result["treatment_duration"] = (
            np.sum(paired_timestamps[:, 1] - paired_timestamps[:, 0]) / 1000000
        )
        result["interrupt_duration"] = (
            result["total_duration"] - result["treatment_duration"]
        )
        return pl.DataFrame(result)

    # endregion

    # region Public methods

    def start_stop_datetimes_array(self) -> npt.ArrayLike:
        """Return a structured 2D array with beam start and stop datetimes.

        Returns
        -------
        npt.ArrayLike
            2D array of beam start and stop datetimes.
        """
        return self._df["datetime"].to_numpy().reshape(-1, 2)

    def start_stop_timestamp_array(self) -> npt.ArrayLike:
        """Return a structured 2D array with beam start and stop timestamps.

        Returns
        -------
        npt.ArrayLike
            2D array of beam start and stop timestamps, in μs.
        """
        return self._df["timestamp"].to_numpy().reshape(-1, 2)

    def to_csv(self, path: str | os.PathLike) -> None:
        """Writes timing dataframe to CSV file.

        Parameters
        ----------
        path : str | os.PathLike
            Path for CSV file to be written.
        """
        self._df.write_csv(path)

    def to_parquet(self, path: str | os.PathLike) -> None:
        """Writes timing dataframe to Parquet file.

        Parameters
        ----------
        path : str | os.PathLike
            Path for the Parquet file to be written.
        """
        self._df.write_parquet(path)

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

    # endregion
