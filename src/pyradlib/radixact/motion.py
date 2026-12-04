"""Motion analysis module.

This module provides functionality for processing of motion data from Synchrony
treatments.
"""

from __future__ import annotations

# authorship information
__author__ = "Scott Crowe"
__email__ = "sb.crowe@gmail.com"
__credits__ = []
__license__ = "GPL3"

# import required code
import logging
import os
import xml.etree.ElementTree as et
from functools import cached_property
from typing import Literal

import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.ticker as mtick
import numpy as np
import numpy.typing as npt
import polars as pl
import seaborn as sns

from pyradlib.radixact.timing import RadixactTiming

logger = logging.getLogger(__name__)


class RadixactSynchronyMotion:
    # region Constructors

    def __init__(self, df: pl.DataFrame) -> RadixactSynchronyMotion:
        """
        Parameters
        ----------
        df : pl.DataFrame
            Dataframe containing relative timestamps of motion data (in sec),
            IEC-X, IEC-Y, and IEC-Z displacements (in mm), and optionally,
            rigid body values, potential diffs and measured deltas (in mm).

        Returns
        -------
        RadixactSynchronyMotion
            The Radixact Synchrony motion data encapsulated with helper functions.
        """
        self._df = df.fill_nan(None)

    @classmethod
    def from_array_likes(
        cls,
        times: npt.ArrayLike,
        target_offset_x: npt.ArrayLike,
        target_offset_y: npt.ArrayLike,
        target_offset_z: npt.ArrayLike,
        rigid_bodys: npt.ArrayLike = None,
        potential_diffs: npt.ArrayLike = None,
        measured_diffs: npt.ArrayLike = None,
    ) -> RadixactSynchronyMotion:
        """_summary_

        Parameters
        ----------
        times : npt.ArrayLike
            Relative timestamps of motion data points, in sec.
        target_offset_x : npt.ArrayLike
            IEC-X or left-right displacements, in mm.
        target_offset_y : npt.ArrayLike
            IEC-Y or superior-inferior displacements, in mm.
        target_offset_z : npt.ArrayLike
            IEC-Z or anterior-posterior displacements, in mm.
        rigid_bodys : npt.ArrayLike, optional
            Rigid body fiducial deformation, in mm.
        potential_diffs : npt.ArrayLike, optional
            Potential difference of uncertainty in model, in mm.
        measured_diffs : npt.ArrayLike, optional
            Measured difference between model and images, in mm.

        Returns
        -------
        RadixactSynchronyMotion
            The Radixact Synchrony motion data encapsulated with helper functions.
        """
        # TODO add timestamp reading
        df_dict = {}
        nan_indices = np.where(np.isnan(times))[0]
        # TODO Verify segment_index and not result_index is appropriate below.
        if len(nan_indices) == 0:
            segment = [1] * len(times)
        else:
            segment = []
            curr_fragment = 1
            curr_index = 0
            for nan_index in nan_indices:
                num_fragment_data_points = nan_index - curr_index
                segment += [curr_fragment] * num_fragment_data_points
                segment += [np.nan]
                curr_index = nan_index + 1
                curr_fragment += 1
            segment.pop()
        df_dict["segment_index"] = segment
        df_dict["delta_time"] = times
        df_dict["target_offset_x"] = target_offset_x
        df_dict["target_offset_y"] = target_offset_y
        df_dict["target_offset_z"] = target_offset_z
        if rigid_bodys is not None:
            df_dict["rigid_body"] = rigid_bodys
        if potential_diffs is not None:
            df_dict["potential_diff"] = potential_diffs
        if measured_diffs is not None:
            df_dict["measured_diff"] = measured_diffs
        df = pl.DataFrame(df_dict)
        df = cls._calculate_additional_offsets(df)
        return cls(df)

    @classmethod
    def from_csv(cls, path: str | os.PathLike) -> RadixactSynchronyMotion:
        """Reads motion data stored in CSV file.

        Parameters
        ----------
        path : str | os.PathLike
            Path to CSV file containing motion data.

        Returns
        -------
        RadixactSynchronyMotion
            The Radixact Synchrony motion data encapsulated with helper functions.
        """
        df = pl.read_csv(path, try_parse_dates=True)
        return cls(df)

    @classmethod
    def from_motion_extractor_csv(
        cls,
        path_x: str | os.PathLike,
        path_y: str | os.PathLike,
        path_z: str | os.PathLike,
    ) -> RadixactSynchronyMotion:
        """Extracts motion data from csv file representing a patient
        treatment fraction fragment, taken from Motion Data Extractor tool.

        Parameters
        ----------
        path_x : str | os.PathLike
            Path to csv file containing IEC-X or left-right motion data.
        path_y : str | os.PathLike
            Path to csv file containing IEC-Y or superior-inferior motion data.
        path_z : str | os.PathLike
            Path to csv file containing IEC-Z or anterior-posterior motion data.

        Returns
        -------
        RadixactSynchronyMotion
            The Radixact Synchrony Motion data encapsulated with helper functions.
        """
        times = np.loadtxt(path_x, delimiter=",", skiprows=1)[:, 0]
        x_displacements = np.loadtxt(path_x, delimiter=",", skiprows=1)[:, 1]
        y_displacements = np.loadtxt(path_y, delimiter=",", skiprows=1)[:, 1]
        z_displacements = np.loadtxt(path_z, delimiter=",", skiprows=1)[:, 1]
        return cls.from_array_likes(
            times, x_displacements, y_displacements, z_displacements
        )

    @classmethod
    def from_npz(cls, path: str | os.PathLike) -> RadixactSynchronyMotion:
        """Reads motion data stored in numpy npz file.

        Parameters
        ----------
        path : str | os.PathLike
            Path to the npz file containing motion data.

        Returns
        -------
        RadixactSynchronyMotion
            The Radixact Synchrony motion data encapsulated with helper functions.
        """
        with np.load(path) as npz_data:
            df = pl.DataFrame(dict(npz_data))
            df = cls._calculate_additional_offsets(df)
            df = cls._calculate_additional_times(df)
            if "tau" in df:
                df = cls._calculate_gantry_and_bev_offset(df)
            return cls(df)

    @classmethod
    def from_parquet(cls, path: str | os.PathLike) -> RadixactSynchronyMotion:
        """Reads motion data stored in parquet file.

        Parameters
        ----------
        path : str | os.PathLike
            Path to parquet file containing motion data.

        Returns
        -------
        RadixactSynchronyMotion
            The Radixact Synchrony motion data encapsulated with helper functions.
        """
        df = pl.read_parquet(path)
        return cls(df)

    @classmethod
    def from_path(cls, path: str | os.PathLike) -> RadixactSynchronyMotion:
        """Reads motion from file, with file format identified by path extension.

        Parameters
        ----------
        path : str | os.PathLike
            Path to file.

        Returns
        -------
        RadixactSynchronyMotion
            The Radixact Synchrony motion data encapsulated with helper functions.
        """
        if path.endswith(".cdms"):
            return cls.from_xml(path)
        elif path.endswith(".csv"):
            return cls.from_csv(path)
        elif path.endswith(".npz"):
            return cls.from_npz(path)
        elif path.endswith(".parquet"):
            return cls.from_parquet(path)
        elif path.endswith(".xml"):
            return cls.from_xml(path)
        else:
            raise ValueError(
                f"Unsupported extension for RadixactSynchronyMotion: {path.split('.')[-1]}"
            )

    @classmethod
    def from_patient_motions(
        cls, motions: list[RadixactSynchronyMotion]
    ) -> RadixactSynchronyMotion:
        """Combines motion data from multiple patients, typically all motions for
        a patient dataset cohort.

        Parameters
        ----------
        motions : list[RadixactSynchronyMotion]
            The patient motions to be combined.

        Returns
        -------
        RadixactSynchronyMotion
            The Radixact Synchrony motion data encapsulated with helper functions.
        """
        result = pl.concat(
            [
                motion._df.with_columns(patient_index=pl.lit(key))
                for key, motion in enumerate(motions)
            ]
        ).select([pl.col("patient_index"), pl.all().exclude("patient_index")])
        logger.info(f"Combined {len(motions)} motion data files")
        return RadixactSynchronyMotion(result)

    @classmethod
    def from_session_motions(
        cls, motions: list[RadixactSynchronyMotion]
    ) -> RadixactSynchronyMotion:
        """Combines motion data from multiple sessions, typically all motions for
        a patient dataset.

        Parameters
        ----------
        motions : list[RadixactSynchronyMotion]
            The session motions to be combined.

        Returns
        -------
        RadixactSynchronyMotion
            The Radixact Synchrony motion data encapsulated with helper functions.
        """
        result = pl.concat(
            [
                motion._df.with_columns(session_index=pl.lit(key))
                for key, motion in enumerate(motions)
            ]
        ).select([pl.col("session_index"), pl.all().exclude("session_index")])
        logger.info(f"Combined {len(motions)} motion data files")
        return RadixactSynchronyMotion(result)

    @classmethod
    def from_xml(cls, path: str | os.PathLike) -> RadixactSynchronyMotion:
        """Extracts motion data from *motionData.xml file representing a patient
        treatment fraction fragment, taken from a Delivery Analysis cache or Patient
        Data Extractor archive.

        Parameters
        ----------
        path : str | os.PathLike
            Path to XML file containing motion data.

        Returns
        -------
        RadixactSynchronyMotion
            The Radixact Synchrony motion data encapsulated with helper functions.

        Notes
        -----
        Motion data are included in Patient Data Extractor archives, though are renamed
        using tokens described within the PatientExportDataBO.xml file. These files are
        also cached as C:/tomo/da/pts/URnumber/*motionData.xml when patient data is
        loaded within the Delivery Analysis tool. There may be multiple files per
        fraction.

        This function has only been validated for version 3 MotionData.xml files.

        Pauses in fractions (e.g. due to user, Synchrony, or system errors) will be
        indicated by numpy.nan. This allows more accurate plotting of the data using
        matplotlib.
        """
        tree = et.parse(path)
        root = tree.getroot()
        dfs = []
        for delivery_segment in root.iter("DeliverySegment"):
            for radiation_results in delivery_segment.iter("RadiationResults"):
                for model_data in radiation_results.iter("ModelData"):
                    data = []
                    for datapoint in model_data.iter("DataPoint"):
                        data.append(
                            {
                                "segment_index": int(delivery_segment[0].text),
                                "result_index": int(radiation_results[0].text),
                                "potential_diff_tolerance": float(model_data[0].text),
                                "measured_diff_tolerance": float(model_data[1].text),
                                "timestamp": int(datapoint[0].text),
                                "potential_diff": float(datapoint[1].text),
                                "rigid_body": float(datapoint[2].text),
                                "target_offset_x": float(datapoint[3][0].text),
                                "target_offset_y": float(datapoint[3][1].text),
                                "target_offset_z": float(datapoint[3][2].text),
                                "measured_diff": float(datapoint[4].text),
                            }
                        )
                    if len(data) > 0:
                        df = pl.DataFrame(data)
                        df = cls._calculate_additional_offsets(df)
                        dfs.append(df)
        if len(dfs) == 0:
            return None
        # Create dataframe
        df = pl.concat(dfs)
        df = cls._calculate_additional_times(df)
        # Remove any non-existent data
        df = df.fill_nan(None)
        df_cleaned = df.select(
            [pl.col(col) for col in df.columns if not df[col].is_null().all()]
        )
        return cls(df_cleaned)

    @classmethod
    def from_xml_and_dat(
        cls, xml_path: str | os.PathLike, dat_path: str | os.PathLike
    ) -> RadixactSynchronyMotion:
        """Extracts motion data during treatment delivery data from *motionData.xml
        file representing a patient treatment fraction fragment, taken from a
        Delivery Analysis cache or Patient Data Extractor archive and telemetry
        timing data file, with gantry angle and beams'eye view target offset.

        Parameters
        ----------
        xml_path : str | os.PathLike
            Path to XML file containing motion data.
        dat_path : str | os.PathLike
            Path to dat file containing telemetry timing data.

        Returns
        -------
        RadixactSynchronyMotion
            The Radixact Synchrony motion data encapsulated with helper functions.

        Notes
        -----
        Motion data are included in Patient Data Extractor archives, though are renamed
        using tokens described within the PatientExportDataBO.xml file. These files are
        also cached as C:/tomo/da/pts/URnumber/*motionData.xml when patient data is
        loaded within the Delivery Analysis tool. There may be multiple files per
        fraction.

        This function has only been validated for version 3 MotionData.xml files.

        Pauses in fractions (e.g. due to user, Synchrony, or system errors) will be
        indicated by numpy.nan. This allows more accurate plotting of the data using
        matplotlib.
        """
        return cls.from_xml(xml_path).apply_timing(RadixactTiming.from_dat(dat_path))

    # endregion

    # region Magic methods

    def __add__(self, other: RadixactSynchronyMotion) -> RadixactSynchronyMotion:
        """Concatenates two motion datasets together.

        Parameters
        ----------
        other : RadixactSynchronyMotion
            The Radixact Synchrony Motion data to be concated to this motion data.

        Returns
        -------
        RadixactSynchronyMotion
            The Radixact Synchrony Motion data encapsulated with helper functions.

        Raises
        ------
        TypeError
            If either self or other is not Radixact Synchrony motion data.
        """
        if not isinstance(other, type(self)):
            raise TypeError("Unsupported operand type for +")
        return type(self)(pl.concat([self._df, other._df]))

    def __len__(self) -> int:
        """Calculates the number of points in the motion data as length.

        Returns
        -------
        int
            Length of motion data, or number of discrete points.
        """
        return len(self._df)

    def __radd__(self, other: RadixactSynchronyMotion) -> RadixactSynchronyMotion:
        """Concatenates two motion datasets together, for sum() functions.

        Parameters
        ----------
        other : RadixactSynchronyMotion
            The Radixact Synchrony Motion data to be concatenated to this motion data.

        Returns
        -------
        RadixactSynchronyMotion
            The Radixact Synchrony Motion data encapsulated with helper functions.
        """
        if other == 0:
            return self
        else:
            return self.__add__(other)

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
        """Calculates motion and adaptation metrics.

        Returns
        -------
        pl.DataFrame
            The calculated motion and adaptation metrics.
        """
        if "patient_index" in self._df:
            result_df = []
            for patient_index, patient_df in self._df.group_by("patient_index"):
                for session_index, session_df in patient_df.group_by("session_index"):
                    result_df.append(
                        self._calculate_metrics(session_df).with_columns(
                            pl.lit(patient_index[0]).alias("patient_index"),
                            pl.lit(session_index[0]).alias("session_index"),
                        )
                    )
                result_df.append(
                    self._calculate_metrics(session_df).with_columns(
                        pl.lit(patient_index[0]).alias("patient_index"),
                        pl.lit(None).alias("session_index"),
                    )
                )
            result_df.append(
                self._calculate_metrics(session_df).with_columns(
                    pl.lit(None).alias("patient_index"),
                    pl.lit(None).alias("session_index"),
                )
            )
            return pl.concat(result_df).select(
                [
                    pl.col("patient_index"),
                    pl.col("session_index"),
                    pl.all().exclude(["patient_index", "session_index"]),
                ]
            )
        elif "session_index" in self._df:
            result_df = []
            for session_index, session_df in self._df.group_by("session_index"):
                result_df.append(
                    self._calculate_metrics(session_df).with_columns(
                        pl.lit(session_index[0]).alias("session_index")
                    )
                )
            result_df.append(
                self._calculate_metrics(session_df).with_columns(
                    pl.lit(None).alias("session_index"),
                )
            )
            return pl.concat(result_df).select(
                [pl.col("session_index"), pl.all().exclude("session_index")]
            )
        else:
            return self._calculate_metrics(self._df)

    # endregion

    # region Public methods

    def apply_timing(self, timing: RadixactTiming) -> RadixactSynchronyMotion:
        """Returns Synchrony motion data during treatment delivery, from each
        delivery session in the dataset, with telemetry timing data applied
        for gantry angle and beam's eye view target offset.

        Parameters
        ----------
        timing : RadixactTiming
            Telemetry timing data corresponding to the Synchrony motion data.

        Returns
        -------
        RadixactSynchronyMotion
            Synchrony motion data during treatment delivery, from each delivery
            session in the dataset, with telemetry timing data applied for gantry
            angle and beam's eye view target offset.
        """
        start_stop_datetimes_array = timing.start_stop_datetimes_array()
        df = self._df.with_columns(
            pl.when(
                pl.any_horizontal(
                    pl.col("datetime").is_between(
                        start_stop_datetimes[0], start_stop_datetimes[1]
                    )
                    for start_stop_datetimes in start_stop_datetimes_array
                )
            )
            .then(pl.lit(True))
            .otherwise(pl.lit(False))
            .alias("beam_on")
        )
        df = df.with_columns(
            pl.when(pl.col("beam_on"))
            .then(
                pl.col("timestamp").map_batches(
                    lambda s: np.interp(
                        s, timing._df["timestamp"] / 1000, timing._df["tau"]
                    ),
                    return_dtype=pl.Float64,
                )
            )
            .otherwise(None)
            .alias("tau"),
        )
        # TODO Rezero motion, add a "beam_time" measure
        # add gantry angles
        df = self._calculate_gantry_and_bev_offset(df)
        return type(self)(df)

    def patient_fraction_less_than_threshold(
        self, offset_type: str = "target_offset_vector", threshold_step: float = 1
    ) -> pl.DataFrame:
        """Calculates the fraction of patient motion statistics less than thresholds,
        intended to provide insight on margin selection.

        Parameters
        ----------
        offset_type : str, optional
            The motion metric percentiles to evaluate against thresholds. Default is
            "target_offset_vector".
        threshold_step : float, optional
            Step width to use to define thresholds against which to evaluate offset
            percentiles, in mm. Default is 1.

        Returns
        -------
        pl.DataFrame
            DataFrame containing defining fraction of patient offset percentiles less
            than calculated thresholds.

        Notes
        -----
        This calculation is inspired by Figure 5(b) of Li et al. (2008), available at
        DOI:10.1016/j.ijrobp.2007.10.049.
        """
        metrics = self.metrics.filter(
            pl.col("session_index").is_null(), pl.col("patient_index").is_not_null()
        )
        return self._fraction_less_than_threshold(metrics, offset_type, threshold_step)

    def plot_motion_boxplot_sns(
        self,
        parameters: list[str] | None = None,
        aspect: int = 1,
        col_wrap: int = 4,
        sharey: bool = False,
    ) -> mpl.Figure:
        """_summary_

        Parameters
        ----------
        parameters : list[str], optional
            The Synchrony paramters to include in the figure. Possible options include:
            "target_offset_x", "target_offset_y", "target_offset_z"
                Target offset in IEC-X, IEC-Y and/or IEC-Z dimensions.
            "target_offset_vector"
                Target offset in 3D space.
            "delta_target_offset_x", "delta_target_offset_y", "delta_target_offset_z"
                Target offset relative to starting position in IEC-X, IEC-Y and/or
                IEC-Z dimensions.
            "delta_target_offset_vector"
                Target offset in 3D space relative to starting position.
            "potential_diff"
                Potential difference or uncertainty in target position calculcation.
            "measured_diff"
                Measured delta or difference between observed and calculated offset.
            "rigid_body"
                Rigid body value describing deformation of fiducial distribution.
            Default is None, in which case target_offset_x, target_offset_y,
            target_offset_z, and target_offset_vector are used.
        aspect : int, optional
            Aspect ratio of each facet. Higher aspect ratios may require change to col_wrap. Default is 1.
        col_wrap : int, optional
            Number of column facets within a row. Default is 4.
        sharey : bool, optional
            Flag for whether facets should share y axes. Default is False.

        Returns
        -------
        mpl.Figure
            Boxplot of values in each dimension.
        """
        if "patient_index" in self._df:
            category_series = "patient_index"
            category_series_alias = "Patient"
        elif "session_index" in self._df:
            category_series = "session_index"
            category_series_alias = "Session"
        else:
            # TODO Add exception or something here ...
            return None
        if parameters is None:
            parameters = [
                "target_offset_x",
                "target_offset_y",
                "target_offset_z",
                "target_offset_vector",
            ]
        mapping = {
            "target_offset_x": "IEC-X target offset",
            "target_offset_y": "IEC-Y target offset",
            "target_offset_z": "IEC-Z target offset",
            "target_offset_vector": "Vector target offset",
            "delta_target_offset_x": "ΔIEC-X target offset",
            "delta_target_offset_y": "ΔIEC-Y target offset",
            "delta_target_offset_z": "ΔIEC-Z target offset",
            "delta_target_offset_vector": "ΔVector target offset",
            "rigid_body": "Rigid body difference",
            "potential_diff": "Potential difference",
            "measured_diff": "Measured difference",
        }
        select = [
            pl.col(col) for col in [category_series] + parameters if col in self._df
        ]
        unpivot_df = (
            self._df.select(select)
            .unpivot(index=[category_series])
            .select(
                [
                    (pl.col(category_series) + 1).alias(category_series_alias),
                    pl.col("variable").replace(mapping).alias("Parameter"),
                    pl.col("value").alias("Distance (mm)"),
                ]
            )
        )
        ax = sns.catplot(
            unpivot_df,
            col="Parameter",
            y="Distance (mm)",
            x=category_series_alias,
            kind="box",
            col_wrap=col_wrap,
            sharey=sharey,
            aspect=aspect,
        )
        ax.set_titles(template="{col_name}")
        return ax.figure

    # TODO Add options to plot data relative to start of treatment, as opposed to tracking
    def plot_motion_histogram(
        self,
        mode: Literal["absolute", "delta", "relative", "starting"] = "absolute",
        fig_size: tuple[float, float] = (12, 4),
        offset_lim: tuple[float, float] | None = None,
        offset_bin: float = 0.25,
        vector_lim: tuple[float, float] | None = None,
        vector_bin: float = 0.25,
        title: str | None = None,
    ) -> mpl.Figure:
        """Generate a histogram plot of distribution of offset values in each dimension.

        Parameters
        ----------
        mode : {'absolute', 'delta', 'relative', 'starting'}, optional
            Indicates whether to use absolute, relative or starting offset. Possible options include:
            "absolute"
                Target offset value relative to planned (inclusive of daily registration).
            "delta"
                Target offset value relative to target offset at start of tracking.
            "relative"
                Target offset value relative to target offset at start of tracking.
            "starting"
                Initial target offset value at start of tracking.
            Default is 'absolute'.
        fig_size : tuple[float, float], optional
            Size of the figure. Default is (12, 4) inches.
        offset_lim : tuple[float, float], optional
            Minimum and maximum bin boundaries for offset. Default is None, in which
            case the limits will be calculated with floor(min) and ceiling(max),
            respectively.
        offset_bin : float, optional
            Bin width. Default is 0.25 mm.
        vector_lim : tuple[float, float], optional
            Minimum and maximum bin boundaries for vector. Default is None, in which
            case the limits will be 0 and ceiling(max).
        vector_bin : float, optional
            Bin width, Default is 0.25 mm.
        title : str, optional
            Title for figure. Default is None.

        Returns
        -------
        mpl.Figure
            Histogram of target offset values in each dimension.
        """
        if mode == "absolute":
            offsets = self._df.select(
                "target_offset_x",
                "target_offset_y",
                "target_offset_z",
                "target_offset_vector",
            ).to_numpy()
        elif mode == "delta" or mode == "relative":
            offsets = self._df.select(
                "delta_target_offset_x",
                "delta_target_offset_y",
                "delta_target_offset_z",
                "delta_target_offset_vector",
            ).to_numpy()
        elif mode == "starting":
            offsets = (
                self._df.filter(pl.col("delta_time") == 0)
                .select(
                    "target_offset_x",
                    "target_offset_y",
                    "target_offset_z",
                    "target_offset_vector",
                )
                .to_numpy()
            )
        fig, axs = plt.subplots(
            ncols=4,
            nrows=1,
            gridspec_kw={"hspace": 0, "wspace": 0},
            constrained_layout=True,
            figsize=fig_size,
        )
        if offset_lim is None:
            min_offset = np.floor(np.min(offsets[:, 0:3]))
            max_offset = np.ceil(np.max(offsets[:, 0:3]))
        else:
            min_offset = offset_lim[0]
            max_offset = offset_lim[1]
        for index, axis in enumerate(["x", "y", "z"]):
            # TODO Don't assume that max_offset - min_offset is divisible by offset_bin
            _y, _x, _ = axs[index].hist(
                np.clip(offsets[:, index], min_offset, max_offset),
                list(
                    np.arange(
                        min_offset,
                        max_offset + offset_bin,
                        offset_bin,
                    )
                ),
                density=False,
            )
            axs[index].axvline(
                np.nanmean(offsets[:, index]),
                color="r",
                linestyle="-",
                label=r"$\bar{"
                + axis
                + r"}$"
                + f"={np.nanmean(offsets[:, index]):0.1f}\n"
                + r"$2\sigma_{"
                + axis
                + r"}$"
                + f"={2 * np.nanstd(offsets[:, index]):0.1f}",
            )
            axs[index].axvline(
                np.nanmean(offsets[:, index]) - 2 * np.nanstd(offsets[:, index]),
                color="r",
                linestyle="--",
                label="_",
            )
            axs[index].axvline(
                np.nanmean(offsets[:, index]) + 2 * np.nanstd(offsets[:, index]),
                color="r",
                linestyle="--",
                label="_",
            )
            axs[index].legend(
                loc="upper right", handlelength=0, handletextpad=0, labelcolor="r"
            )
            axs[index].set_xlim((min_offset, max_offset))
            axs[index].ticklabel_format(scilimits=[-3, 3])
        if mode == "absolute" or mode == "starting":
            axs[0].set_title("IEC-X (left-right)")
            axs[1].set_title("IEC-Y (sup-inf)")
            axs[2].set_title("IEC-Z (ant-post)")
        elif mode == "delta" or mode == "relative":
            axs[0].set_title("ΔIEC-X (left-right)")
            axs[1].set_title("ΔIEC-Y (sup-inf)")
            axs[2].set_title("ΔIEC-Z (ant-post)")
        if vector_lim is None:
            min_vector = 0
            max_vector = np.ceil(np.max(offsets[:, 3]))
        else:
            min_vector = vector_lim[0]
            max_vector = vector_lim[1]
        axs[3].hist(
            np.clip(offsets[:, 3], min_vector, max_vector),
            list(
                np.arange(
                    min_vector,
                    max_vector + vector_bin,
                    vector_bin,
                )
            ),
            density=False,
            cumulative=-1,
        )
        axs[3].axvline(
            np.nanpercentile(offsets[:, 3], 95),
            color="g",
            linestyle="-",
            label="$r_{95}$" + f"={np.percentile(offsets[:, 3], 95):0.1f}",
        )
        axs[3].legend(
            loc="upper right", handlelength=0, handletextpad=0, labelcolor="g"
        )
        axs[3].set_xlim((min_vector, max_vector))
        axs[3].ticklabel_format(scilimits=[-3, 3])
        if mode == "absolute":
            axs[3].set_title("r (vector)")
        elif mode == "delta" or mode == "relative":
            axs[3].set_title("Δr (vector)")
        fig.supylabel("Number of data points")
        if mode == "absolute":
            fig.supxlabel("Target offset relative to position at registration (mm)")
        elif mode == "delta" or mode == "relative":
            fig.supxlabel(
                "Target offset relative to position at start of tracking (mm)"
            )
        elif mode == "starting":
            fig.supxlabel(
                "Initial target offset relative to position at registration, at start of tracking (mm)"
            )
        if title is not None:
            fig.suptitle(title)
        return fig

    def plot_motion_histogram_sns(
        self,
        parameters: list[str] | None = None,
        binwidth: float = 0.25,
        col_wrap: int = 4,
        sharex: bool = False,
        sharey: bool = True,
    ) -> mpl.Figure:
        """Generate a histogram plot of distribution of offset values in each dimension,
        using the Seaborn module.

        Parameters
        ----------
        parameters : list[str], optional
            The Synchrony paramters to include in the figure. Possible options include:
            "target_offset_x", "target_offset_y", "target_offset_z"
                Target offset in IEC-X, IEC-Y and/or IEC-Z dimensions.
            "target_offset_vector"
                Target offset in 3D space.
            "delta_target_offset_x", "delta_target_offset_y", "delta_target_offset_z"
                Target offset relative to starting position in IEC-X, IEC-Y and/or
                IEC-Z dimensions.
            "delta_target_offset_vector"
                Target offset in 3D space relative to starting position.
            "potential_diff"
                Potential difference or uncertainty in target position calculcation.
            "measured_diff"
                Measured delta or difference between observed and calculated offset.
            "rigid_body"
                Rigid body value describing deformation of fiducial distribution.
            Default is None, in which case target_offset_x, target_offset_y,
            target_offset_z, and target_offset_vector are used.
        binwidth: float, optional.
            Width of bin, in mm. Default is 0.25 (mm).
        col_wrap : int, optional
            Number of column facets within a row. Default is 4.
        sharex : bool, optional
            Flag for whether facets should share x axes. Default is False.
        sharey : bool, optional
            Flag for whether facets should share y axes. Default is True.

        Returns
        -------
        mpl.Figure
            Histogram of target offset values in each dimension.
        """
        if parameters is None:
            parameters = [
                "target_offset_x",
                "target_offset_y",
                "target_offset_z",
                "target_offset_vector",
            ]
        mapping = {
            "target_offset_x": "IEC-X target offset",
            "target_offset_y": "IEC-Y target offset",
            "target_offset_z": "IEC-Z target offset",
            "target_offset_vector": "Vector target offset",
            "delta_target_offset_x": "ΔIEC-X target offset",
            "delta_target_offset_y": "ΔIEC-Y target offset",
            "delta_target_offset_z": "ΔIEC-Z target offset",
            "delta_target_offset_vector": "ΔVector target offset",
            "rigid_body": "Rigid body difference",
            "potential_diff": "Potential difference",
            "measured_diff": "Measured difference",
        }
        select = [
            pl.col(col)
            for col in ["session_index", "delta_time"] + parameters
            if col in self._df
        ]
        unpivot_df = (
            self._df.select(select)
            .unpivot(index=["session_index", "delta_time"])
            .select(
                [
                    (pl.col("session_index") + 1).alias("Session"),
                    pl.col("variable").replace(mapping).alias("Parameter"),
                    pl.col("value").alias("Distance (mm)"),
                    pl.col("delta_time").alias("Time (s)"),
                ]
            )
        )
        ax = sns.FacetGrid(
            unpivot_df, col="Parameter", col_wrap=col_wrap, sharex=sharex, sharey=sharey
        )
        ax.map(sns.histplot, "Distance (mm)", binwidth=binwidth)
        ax.set_titles(template="{col_name}")
        return ax.figure

    def plot_patient_fraction_less_than_threshold(
        self,
        offset_type: str = "target_offset_vector",
        threshold_step: float = 1,
        figsize=(12, 4),
    ) -> mpl.Figure:
        """Plots patient offset percentile fractions less than threshold data.

        Parameters
        ----------
        offset_type : str, optional
            The motion metric percentiles to evaluate against thresholds. Default is
            "target_offset_vector".
        threshold_step : float, optional
            Step width to use to define thresholds against which to evaluate offset
            percentiles, in mm. Default is 1.
        figsize : tuple, optional
            Figure size. Default is (12, 4), i.e., 12 by 4 inches.

        Returns
        -------
        mpl.Figure
            Figure showing fraction of patient offset percentiles less than a
            threshold.

        Notes
        -----
        This figure is inspired by Figure 5(b) of Li et al. (2008), available at
        DOI:10.1016/j.ijrobp.2007.10.049.
        """
        df = self.session_fraction_less_than_threshold(offset_type, threshold_step)
        return self._plot_fraction_less_than_threshold(
            df, "patient", offset_type, figsize
        )

    def plot_session_fraction_less_than_threshold(
        self,
        offset_type: str = "target_offset_vector",
        threshold_step: float = 1,
        figsize=(12, 4),
    ) -> mpl.Figure:
        """Plots session offset percentile fractions less than threshold data.

        Parameters
        ----------
        offset_type : str, optional
            _description_, by default "target_offset_vector"
        threshold_step : float, optional
            _description_, Default is 1 mm.
        figsize : tuple, optional
            Figure size. Default is (12, 4), i.e., 12 by 4 inches.

        Returns
        -------
        mpl.Figure
            Figure showing fraction of session offset percentiles less than a
            threshold.

        Notes
        -----
        This figure is inspired by Figure 5(b) of Li et al. (2008), available at
        DOI:10.1016/j.ijrobp.2007.10.049.
        """
        df = self.session_fraction_less_than_threshold(offset_type, threshold_step)
        return self._plot_fraction_less_than_threshold(
            df, "session", offset_type, figsize
        )

    def plot_target_offset_greater_than_threshold(
        self, threshold_step: float = 0.1, threshold_limit: float | None = None
    ) -> mpl.Figure:
        """Plots the fraction of target offset data that is greater than a
        variable threshold.

        Parameters
        ----------
        threshold_step : float, optional
            Threshold step or resolution, in mm. Default is 0.1 mm.
        threshold_limit : float or None, optional
            Threshold limit, beyond which fraction is not calculation, in mm. Default
            is None, in which case no limit will be applied.

        Returns
        -------
        mpl.Figure
            Figure showing fraction of data where target offset is greater than a
            variable threshold.

        Notes
        -----
        This calculation is inspired by Figure 1 of Adamson et al. (2010), available at
        DOI:10.1016/j.ijrobp.2009.09.027.
        """
        df = self.target_offset_greater_than_threshold(threshold_step, threshold_limit)
        mapping = {
            "fraction_target_offset_vector": "Vector target offset",
            "fraction_delta_target_offset_vector": "ΔVector target offset",
        }
        unpivot_df = df.unpivot(index=["threshold"]).select(
            [
                pl.col("threshold").alias("Threshold (mm)"),
                pl.col("variable").replace(mapping).alias("Target offset type"),
                pl.col("value").alias("Fraction of target offset data ≥ threshold"),
            ]
        )
        ax = sns.lineplot(
            data=unpivot_df,
            x="Threshold (mm)",
            y="Fraction of target offset data ≥ threshold",
            hue="Target offset type",
        )
        ax.set(yscale="log")
        ax.yaxis.set_major_formatter(mtick.ScalarFormatter())
        ax.yaxis.get_major_formatter().set_scientific(False)
        return ax.figure

    def session_fraction_less_than_threshold(
        self, offset_type: str = "target_offset_vector", threshold_step: float = 1
    ) -> pl.DataFrame:
        """Calculates the fraction of session motion statistics less than thresholds,
        intended to provide insight on margin selection.

        Parameters
        ----------
        offset_type : str, optional
            The motion metric percentiles to evaluate against thresholds. Default is
            "target_offset_vector".
        threshold_step : float, optional
            Step width to use to define thresholds against which to evaluate offset
            percentiles, in mm. Default is 1.

        Returns
        -------
        pl.DataFrame
            DataFrame containing defining fraction of session offset percentiles less
            than calculated thresholds.

        Notes
        -----
        This calculation is inspired by Figure 5(b) of Li et al. (2008), available at
        DOI:10.1016/j.ijrobp.2007.10.049.
        """
        metrics = self.metrics.filter(pl.col("session_index").is_not_null())
        return self._fraction_less_than_threshold(metrics, offset_type, threshold_step)

    def target_offset_greater_than_threshold(
        self, threshold_step: float = 0.1, threshold_limit: float | None = None
    ) -> pl.DataFrame:
        """Calculates the fraction of target offset data that is greater than a
        variable threshold.

        Parameters
        ----------
        threshold_step : float, optional
            Threshold step or resolution, in mm. Default is 0.1 mm.
        threshold_limit : float or None, optional
            Threshold limit, beyond which fraction is not calculation, in mm. Default
            is None, in which case no limit will be applied.

        Returns
        -------
        pl.DataFrame
            DataFrame defining fraction of data where target offset is greater than a
            variable threshold.

        Notes
        -----
        This calculation is inspired by Figure 1 of Adamson et al. (2010), available at
        DOI:10.1016/j.ijrobp.2009.09.027.
        """
        target_offset_max = (
            self._df.select(["target_offset_vector", "delta_target_offset_vector"])
            .max()
            .to_numpy()
            .max()
        )
        if not threshold_limit is None:
            target_offset_max = max(target_offset_max, threshold_limit)
        threshold_df = pl.DataFrame(
            {
                "threshold": np.arange(
                    0, target_offset_max + 2 * threshold_step, threshold_step
                )
            }
        )
        return (
            self._df.join(threshold_df, how="cross")
            .group_by("threshold")
            .agg(
                [
                    (pl.col("target_offset_vector") >= pl.col("threshold"))
                    .mean()
                    .alias("fraction_target_offset_vector"),
                    (pl.col("delta_target_offset_vector") >= pl.col("threshold"))
                    .mean()
                    .alias("fraction_delta_target_offset_vector"),
                ]
            )
            .sort("threshold")
        )

    def to_csv(self, path: str | os.PathLike) -> None:
        """Writes motion data to CSV file.

        Parameters
        ----------
        path : str | os.PathLike
            Path for CSV file to be written.

        Returns
        -------
        None
        """
        self._df.write_csv(path)

    def to_npz(self, path: str | os.PathLike, compress: bool = True) -> None:
        """Writes motion data to numpy npz file.

        Parameters
        ----------
        path : str | os.PathLike
            Path for npz file to be written.
        compress : bool, optional
            Flag to indicate whether to compress npz. Default is True.
        """
        data_dict = {}
        if "timestamp" in self._df:
            data_dict["timestamp"] = self._df["timestamp"].to_numpy()
        else:
            data_dict["delta_time"] = self._df["delta_time"].to_numpy()
        for col in [
            "tau",
            "target_offset_x",
            "target_offset_y",
            "target_offset_z",
            "rigid_body",
            "potential_diff",
            "measured_diff",
            "potential_diff_tolerance",
            "measured_diff_tolerance",
        ]:
            if col in self._df:
                data_dict[col] = self._df[col].to_numpy()
        method = np.savez_compressed if compress else np.savez
        method(path, **data_dict)

    def to_parquet(self, path: str | os.PathLike) -> None:
        """Writes motion data to parquet file.

        Parameters
        ----------
        path : str | os.PathLike
            Path for parquet file to be written.
        """
        self._df.write_parquet(path)

    def to_path(self, path: str | os.PathLike) -> None:
        """Writes motion data to file. Type of file identified by extension.

        Parameters
        ----------
        path : str | os.PathLike
            Path of the file to be written.
        """
        if path.endswith(".csv"):
            self.to_csv(path)
        elif path.endswith(".npz"):
            self.to_npz(path)
        elif path.endswith(".parquet"):
            self.to_parquet(path)
        else:
            raise ValueError(
                f"Unsupported extension for RadixactTiming: {path.split('.')[-1]}"
            )

    # endregion

    # region Private methods

    # endregion

    # region Static methods

    @staticmethod
    def _calculate_additional_offsets(df: pl.DataFrame) -> pl.DataFrame:
        """Calculates vector and delta offset values for dataframe.

        Parameters
        ----------
        df : pl.DataFrame
            DataFrame containing target offsets in x, y and z dimensions.

        Returns
        -------
        pl.DataFrame
            DataFrame containing vector and delta offset values.
        """
        return df.with_columns(
            ((pl.col("target_offset_x") ** 2) + (pl.col("target_offset_z") ** 2))
            .sqrt()
            .alias("target_offset_xz"),
            (
                (pl.col("target_offset_x") ** 2)
                + (pl.col("target_offset_y") ** 2)
                + (pl.col("target_offset_z") ** 2)
            )
            .sqrt()
            .alias("target_offset_vector"),
            (pl.col("target_offset_x") - pl.col("target_offset_x").first()).alias(
                "delta_target_offset_x"
            ),
            (pl.col("target_offset_y") - pl.col("target_offset_y").first()).alias(
                "delta_target_offset_y"
            ),
            (pl.col("target_offset_z") - pl.col("target_offset_z").first()).alias(
                "delta_target_offset_z"
            ),
        ).with_columns(
            (
                (pl.col("delta_target_offset_x") ** 2)
                + (pl.col("delta_target_offset_y") ** 2)
                + (pl.col("delta_target_offset_z") ** 2)
            )
            .sqrt()
            .alias("delta_target_offset_vector")
        )

    @staticmethod
    def _calculate_additional_times(df: pl.DataFrame) -> pl.DataFrame:
        """Calculates delta time and datetimes for dataframe.

        Parameters
        ----------
        df : pl.DataFrame
            DataFrame containing timestamps.

        Returns
        -------
        pl.DataFrame
            DataFrame containing delta time and datetimes.
        """
        return df.with_columns(
            ((pl.col("timestamp") - pl.col("timestamp").first()) / 1000).alias(
                "delta_time"
            )
        ).with_columns(pl.from_epoch("timestamp", time_unit="ms").alias("datetime"))

    @staticmethod
    def _calculate_gantry_and_bev_offset(df: pl.DataFrame) -> pl.DataFrame:
        """Calculates gantry angle and lateral beam's eye view target offset.

        Parameters
        ----------
        df : pl.DataFrame
            DataFrame containing tau, and IEC-X and IEC-Z target offset values.

        Returns
        -------
        pl.DataFrame
            DataFrame containing gantry angle and beam's eye view target offset.
        """
        return (
            df.with_columns(
                pl.when(pl.col("beam_on"))
                .then(((pl.col("tau") % 51) * (360 / 51) - (180 / 51)) % 360)
                .otherwise(None)
                .alias("gantry_angle")
            )
            .with_columns(
                pl.when(pl.col("beam_on"))
                .then(
                    pl.col("gantry_angle").radians().cos() * pl.col("target_offset_x")
                    - pl.col("gantry_angle").radians().sin() * pl.col("target_offset_z")
                )
                .otherwise(None)
                .alias("target_offset_lateral_bev")
            )
            .with_columns(
                pl.when(pl.col("beam_on"))
                .then(pl.col("target_offset_lateral_bev").abs())
                .otherwise(None)
                .alias("target_offset_lateral_bev_vector")
            )
            .with_columns(
                pl.when(pl.col("beam_on"))
                .then(
                    pl.col("target_offset_lateral_bev")
                    - (
                        (pl.col("target_offset_lateral_bev") / 6.25).round(
                            0, mode="half_away_from_zero"
                        )
                        * 6.25
                    )
                )
                .otherwise(None)
                .alias("target_offset_lateral_residual")
            )
            .with_columns(
                pl.when(pl.col("beam_on"))
                .then(pl.col("target_offset_lateral_residual").abs())
                .otherwise(None)
                .alias("target_offset_lateral_residual_vector")
            )
        )

    @staticmethod
    def _calculate_metrics(df: pl.DataFrame) -> pl.DataFrame:
        df_results = []
        # Include datetime stamp
        df_results.append(
            df.select(
                [
                    pl.col("datetime").first().alias("datetime_start"),
                    pl.col("datetime").last().alias("datetime_end"),
                ]
            )
        )
        # Calculate duration (or skip, if motion contains multiple deliveries)
        if (
            len(df.select("delta_time").to_numpy())
            == np.count_nonzero(df.select("delta_time").to_numpy()) + 1
        ):
            df_results.append(
                df.select(
                    [
                        (
                            pl.col("delta_time").last() - pl.col("delta_time").first()
                        ).alias("duration"),
                        pl.col("delta_time").count().alias("num_data_points"),
                    ]
                )
            )
        else:
            df_results.append(
                df.select(
                    [
                        pl.lit(None).alias("duration"),
                        pl.col("delta_time").count().alias("num_data_points"),
                    ]
                )
            )
        # Calculate IEC-X, IEC-Y, IEC-Z metrics
        for col in ["target_offset_x", "target_offset_y", "target_offset_z"]:
            df_results.append(
                df.select(
                    [
                        pl.col(col).first().alias("starting_" + col),
                        pl.col(col).mean().alias("mean_" + col),
                        pl.col(col).std().alias("standard_deviation_" + col),
                        pl.col(col).median().alias("median_" + col),
                        (pl.col(col).quantile(0.75) - pl.col(col).quantile(0.25)).alias(
                            "interquartile_range_" + col
                        ),
                        (pl.col(col).quantile(0.9) - pl.col(col).quantile(0.1)).alias(
                            "interdecile_range_" + col
                        ),
                        (pl.col(col).quantile(0.95) - pl.col(col).quantile(0.05)).alias(
                            "5pc_trimmed_range_" + col
                        ),
                        (pl.col(col).max() - pl.col(col).min()).alias("range_" + col),
                        (pl.col(col).abs().quantile(0.95)).alias(
                            "95th_percentile_absolute_" + col
                        ),
                        pl.col("delta_" + col).mean().alias("mean_delta_" + col),
                        pl.col("delta_" + col).median().alias("median_delta_" + col),
                    ]
                )
            )
        # Calculate beam's eye view metrics
        for col in [
            series
            for series in [
                "target_offset_lateral_bev",
                "target_offset_lateral_residual",
            ]
            if series in df.columns
        ]:
            df_results.append(
                df.select(
                    [
                        pl.col(col).mean().alias("mean_" + col),
                        pl.col(col).std().alias("standard_deviation_" + col),
                        pl.col(col).median().alias("median_" + col),
                        (pl.col(col).quantile(0.75) - pl.col(col).quantile(0.25)).alias(
                            "interquartile_range_" + col
                        ),
                        (pl.col(col).quantile(0.9) - pl.col(col).quantile(0.1)).alias(
                            "interdecile_range_" + col
                        ),
                        (pl.col(col).quantile(0.95) - pl.col(col).quantile(0.05)).alias(
                            "5pc_trimmed_range_" + col
                        ),
                        (pl.col(col).max() - pl.col(col).min()).alias("range_" + col),
                    ]
                )
            )
        # Calculate vector displacement and tracking metrics
        for col in [
            series
            for series in [
                "target_offset_vector",
                "delta_target_offset_vector",
                "potential_diff",
                "rigid_body",
                "measured_diff",
            ]
            if series in df.columns
        ]:
            df_results.append(
                df.select(
                    [
                        pl.col(col).mean().alias("mean_" + col),
                        pl.col(col).std().alias("standard_deviation_" + col),
                        pl.col(col).median().alias("median_" + col),
                        pl.col(col).quantile(0.8).alias("80th_percentile_" + col),
                        pl.col(col).quantile(0.9).alias("90th_percentile_" + col),
                        pl.col(col).quantile(0.95).alias("95th_percentile_" + col),
                        pl.col(col).max().alias("maximum_" + col),
                    ]
                )
            )
        # Calculate adaptation metrics
        df_results.append(
            df.select(
                [
                    (
                        (pl.col("target_offset_y").abs() > 12.5).sum()
                        / pl.col("delta_time").count()
                    ).alias("fraction_target_offset_y_exceeding_12.5"),
                    (
                        (pl.col("target_offset_y").abs() > 20).sum()
                        / pl.col("delta_time").count()
                    ).alias("fraction_target_offset_y_exceeding_20"),
                    (
                        (
                            (
                                (3.125 / pl.col("target_offset_xz"))
                                .arccos()
                                .fill_nan(0)
                                * 2
                                / np.pi
                            ).mean()
                        ).alias("fraction_target_offset_xz_exceeding_3.125")
                    ),
                    (
                        (
                            (
                                (4 / pl.col("target_offset_xz")).arccos().fill_nan(0)
                                * 2
                                / np.pi
                            ).mean()
                        ).alias("fraction_target_offset_xz_exceeding_4")
                    ),
                ]
            )
        )
        if "target_offset_lateral_bev" in df.columns:
            df_results.append(
                df.select(
                    [
                        (
                            (pl.col("target_offset_lateral_bev").abs() > 3.125).sum()
                            / pl.col("delta_time").count()
                        ).alias("fraction_target_offset_lateral_bev_exceeding_3.125"),
                        (
                            (pl.col("target_offset_lateral_bev").abs() > 4).sum()
                            / pl.col("delta_time").count()
                        ).alias("fraction_target_offset_lateral_bev_exceeding_4"),
                    ]
                )
            )
        if "target_offset_lateral_residual" in df.columns:
            df_results.append(
                df.select(
                    [
                        (
                            (pl.col("target_offset_lateral_residual").abs() > 1).sum()
                            / pl.col("delta_time").count()
                        ).alias("fraction_target_offset_lateral_residual_exceeding_1"),
                        (
                            (pl.col("target_offset_lateral_residual").abs() > 2).sum()
                            / pl.col("delta_time").count()
                        ).alias("fraction_target_offset_lateral_residual_exceeding_2"),
                    ]
                )
            )
        # Return combined calculated metrics
        return pl.concat(df_results, how="horizontal")

    @staticmethod
    def _fraction_less_than_threshold(
        metrics: pl.DataFrame,
        offset_type: str = "target_offset_vector",
        threshold_step: float = 1,
    ) -> pl.DataFrame:
        """Calculates the fraction of motion statistics less than thresholds,
        intended to provide insight on margin selection.

        Parameters
        ----------
        metrics : pl.DataFrame
            The motion metrics containing offset percentiles r80, r90, r95 and r100.
        offset_type : str, optional
            The motion metric percentiles to evaluate against thresholds. Default is
            "target_offset_vector".
        threshold_step : float, optional
            Step width to use to define thresholds against which to evaluate offset
            percentiles, in mm. Default is 1.

        Returns
        -------
        pl.DataFrame
            DataFrame containing defining fraction of offset percentiles less than
            calculated thresholds.

        Notes
        -----
        This calculation is inspired by Figure 5(b) of Li et al. (2008), available at
        DOI:10.1016/j.ijrobp.2007.10.049.
        """
        r80 = metrics.select(pl.col(f"80th_percentile_{offset_type}")).to_numpy()
        r90 = metrics.select(pl.col(f"90th_percentile_{offset_type}")).to_numpy()
        r95 = metrics.select(pl.col(f"95th_percentile_{offset_type}")).to_numpy()
        r100 = metrics.select(pl.col(f"maximum_{offset_type}")).to_numpy()
        result_dict = {}
        thresholds = np.arange(
            0, int(np.max(np.ceil(r100))) + threshold_step, threshold_step
        )
        result_dict["thresholds"] = thresholds
        result_dict["fraction_r80"] = [
            np.count_nonzero(r80 < threshold) / len(r80) for threshold in thresholds
        ]
        result_dict["fraction_r90"] = [
            np.count_nonzero(r90 < threshold) / len(r90) for threshold in thresholds
        ]
        result_dict["fraction_r95"] = [
            np.count_nonzero(r95 < threshold) / len(r95) for threshold in thresholds
        ]
        result_dict["fraction_r100"] = [
            np.count_nonzero(r100 < threshold) / len(r100) for threshold in thresholds
        ]
        return pl.DataFrame(result_dict)

    @staticmethod
    def _plot_fraction_less_than_threshold(
        fraction_less_than_threshold_df: pl.DataFrame,
        grouping: Literal["patient", "session"],
        offset_type: str,
        figsize=(12, 4),
    ) -> mpl.Figure:
        """Plots offset percentile fractions less than threshold data.

        Parameters
        ----------
        fraction_less_than_threshold_df : pl.DataFrame
            DataFrame containing offset percentile fraction less than threshold data.
        grouping : {'patient', 'session'}
            Description of grouping used for dataframe.
        offset_type : str, optional
            The motion metric percentiles to evaluate against thresholds.
        figsize : tuple, optional
            Figure size. Default is (12, 4), i.e., 12 by 4 inches.

        Returns
        -------
        mpl.Figure
            Figure showing fraction of offset percentiles less than a threshold.

        Notes
        -----
        This figure is inspired by Figure 5(b) of Li et al. (2008), available at
        DOI:10.1016/j.ijrobp.2007.10.049.
        """
        offset_type_label = (
            (" ".join([offset_type.split("_")[-1]] + offset_type.split("_")[0:-1]))
            .replace("x ", "IEC-X ")
            .replace("y ", "IEC-Y ")
            .replace("z ", "IEC-Z ")
            .replace("delta ", "Relative ")
            .replace("vector ", "Vector ")
            .replace(" Vector", " vector")
        )
        fig, ax = plt.subplots(1, 1, figsize=figsize)
        ax.axhline(0.95, color="grey", linestyle="--")
        ax.plot(
            fraction_less_than_threshold_df["thresholds"],
            fraction_less_than_threshold_df["fraction_r80"],
            label=f"for 80% of {grouping} tracking time",
        )
        ax.plot(
            fraction_less_than_threshold_df["thresholds"],
            fraction_less_than_threshold_df["fraction_r90"],
            label=f"for 90% of {grouping} tracking time",
        )
        ax.plot(
            fraction_less_than_threshold_df["thresholds"],
            fraction_less_than_threshold_df["fraction_r95"],
            label=f"for 95% of {grouping} tracking time",
        )
        ax.plot(
            fraction_less_than_threshold_df["thresholds"],
            fraction_less_than_threshold_df["fraction_r100"],
            label=f"for 100% of {grouping} tracking time",
        )
        ax.set_xlim(
            fraction_less_than_threshold_df["thresholds"][0],
            fraction_less_than_threshold_df["thresholds"][-1],
        )
        ax.yaxis.set_major_formatter(mtick.PercentFormatter(xmax=1))
        ax.set_xlabel(f"{offset_type_label} threshold (mm)")
        y_label = offset_type_label.replace("Relative", "relative").replace(
            "Vector", "vector"
        )
        ax.set_ylabel(f"Percentage of {grouping}s with \n{y_label} less than threshold")
        ax.legend()
        return fig

    # endregion
