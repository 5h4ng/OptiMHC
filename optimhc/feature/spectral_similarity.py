import logging
import re
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd

from optimhc import utils
from optimhc.feature.base_feature_generator import BaseFeatureGenerator
from optimhc.feature.factory import feature_generator_factory
from optimhc.feature.numba_utils import align_peaks, compute_similarity_features
from optimhc.parser import extract_mzml_data
from optimhc.peptidoform import to_proforma
from optimhc.prediction.koina import KoinaMS2Predictor, raw_predictions
from optimhc.prediction.ms2 import MS2Prediction, MS2Predictor, predict_candidates

logger = logging.getLogger(__name__)


class SpectralSimilarityFeatureGenerator(BaseFeatureGenerator):
    """
    Feature generator for calculating similarity between experimental and predicted spectra.

    This class works through the following steps:
    1. Extract experimental spectral data from mzML files
    2. Use Koina for theoretical spectra prediction
    3. Align experimental and predicted spectra
    4. Calculate similarity metrics as features

    Parameters
    ----------
    spectrum_ids : list of str or int
        Candidate identifiers returned in the original order as ``spectrum_id``.
    peptides : list of str
        Peptide sequences, optionally with bracketed modification tags.
    charges : list of int
        List of charge states.
    scan_ids : list of int
        List of scan IDs.
    mz_file_paths : list of str
        List of mzML file paths.
    model_type : str
        Koina prediction model name, for example
        ``AlphaPeptDeep_ms2_generic``.
    collision_energies : list of float, optional
        Collision energy for each PSM when required by the selected model.
    instruments : list of str, optional
        Instrument type for each PSM when required by the selected model.
    fragmentation_types : list of str, optional
        Fragmentation type for each PSM when required by the selected model.
    remove_pre_nxt_aa : bool
        Whether to remove flanking previous/next amino acids from peptide sequences.
        Default is False.
    mod_dict : dict, optional
        Deprecated literal replacements applied before sharing MS2 requests.
    url : str
        Koina server URL, default is "koina.wilhelmlab.org:443".
    ssl : bool
        Whether to use SSL for the Koina connection. Default is True.
    top_n : int
        Number of top peaks to use for alignment, default is 36.
    tolerance_ppm : float
        Mass tolerance for alignment in ppm, default is 20.
    """

    def __init__(
        self,
        spectrum_ids: List[str],
        peptides: List[str],
        charges: List[int],
        scan_ids: List[int],
        mz_file_paths: List[str],
        model_type: str,
        collision_energies: List[float] = None,
        instruments: List[str] = None,
        fragmentation_types: List[str] = None,
        remove_pre_nxt_aa: bool = False,
        mod_dict: Optional[Dict[str, str]] = None,
        url: str = "koina.wilhelmlab.org:443",
        ssl: bool = True,
        top_n: int = 36,
        tolerance_ppm: float = 20,
    ):
        self.spectrum_ids = spectrum_ids
        self.peptides = peptides
        self.charges = charges
        self.scan_ids = scan_ids
        self.mz_file_paths = mz_file_paths
        self.model_type = model_type
        self.collision_energies = collision_energies
        self.instruments = instruments
        self.fragmentation_types = fragmentation_types
        self.remove_pre_nxt_aa = remove_pre_nxt_aa
        self.mod_dict = mod_dict
        self.url = url
        self.ssl = ssl
        self.top_n = top_n
        self.tolerance_ppm = tolerance_ppm
        self.results = None
        self._prediction: MS2Prediction | None = None
        self._predictor: MS2Predictor = KoinaMS2Predictor(model_type, url, ssl)

        logger.info(f"Initializing SpectralSimilarityFeatureGenerator with {len(peptides)} PSMs")
        logger.info(f"Using model: {self.model_type}")

        self.df = pd.DataFrame(
            {
                "spectrum_id": self.spectrum_ids,
                "scan": self.scan_ids,
                "peptide": self.peptides,
                "charge": self.charges,
                "mz_file_path": self.mz_file_paths,
            }
        )

        if self.mod_dict:
            logger.warning(
                "MS2 modificationMap (Python mod_dict) is deprecated. Review the substitutions "
                "and use reader-resolved modifications before removing the map."
            )
        self.df["processed_peptide"] = self.df["peptide"].apply(self._preprocess_peptide)
        self._precursors = pd.DataFrame(
            {
                "psm_id": spectrum_ids,
                "sequence": self.df["processed_peptide"],
                "mods": "",
                "mod_sites": "",
                "charge": charges,
            }
        )
        for field, values in (
            ("nce", collision_energies),
            ("instrument", instruments),
            ("fragmentation", fragmentation_types),
        ):
            if values is not None:
                self._precursors[field] = values
        logger.info(f"Received {len(self.df)} PSMs for spectral similarity feature generation")

    @property
    def id_column(self) -> List[str]:
        """
        Returns a list of input columns required for the feature generator.
        """
        return ["spectrum_id", "peptide", "charge"]

    @property
    def feature_columns(self) -> List[str]:
        """
        Returns a list of feature columns generated by the feature generator.
        """
        return [
            "spectral_angle_similarity",
            "cosine_similarity",
            "pearson_correlation",
            "spearman_correlation",
            "mean_squared_error",
            "unweighted_entropy_similarity",
            "predicted_seen_nonzero",
            "predicted_not_seen",
        ]

    def input_df(self) -> pd.DataFrame:
        """
        Return the generated features as a DataFrame.

        Returns
        -------
        pd.DataFrame
            DataFrame containing the generated features.
        """
        return self.df

    def _preprocess_peptide(self, peptide: str) -> str:
        """Apply legacy substitutions and convert residue U outside bracketed tags."""
        processed_peptide = peptide

        if self.remove_pre_nxt_aa:
            processed_peptide = utils.strip_flanking_and_charge(processed_peptide)

        if self.mod_dict is not None:
            for mod, replacement in self.mod_dict.items():
                processed_peptide = processed_peptide.replace(mod, replacement)

        pieces = re.split(r"(\[[^\]]*\])", processed_peptide)
        if any("U" in part for part in pieces[::2]):
            logger.warning("Replacing residue U with C for MS2 prediction only.")
            pieces[::2] = [part.replace("U", "C") for part in pieces[::2]]
        return "".join(pieces)

    def _extract_experimental_spectra(self) -> pd.DataFrame:
        """
        Extract experimental spectral data from mzML files.

        Returns
        -------
        pd.DataFrame
            DataFrame containing experimental spectral data.

        Notes
        -----
        The method groups scan IDs by file path for efficiency and extracts
        spectral data from each mzML file. The resulting DataFrame contains
        m/z values, intensities, and associated metadata for each spectrum.
        """
        logger.info("Extracting experimental spectral data...")

        # Group scan IDs by file path for efficiency
        file_to_scans = {}
        for i, row in self.df.iterrows():
            scan_id = row["scan"]
            file_path = row["mz_file_path"]
            if file_path not in file_to_scans:
                file_to_scans[file_path] = []
            file_to_scans[file_path].append(scan_id)

        exp_spectra_dfs = []
        for file_path, scan_ids in file_to_scans.items():
            logger.info(f"Extracting {len(scan_ids)} scans from {file_path}")
            spectra_df = extract_mzml_data(file_path, scan_ids)
            spectra_df["mz_file_path"] = file_path
            exp_spectra_dfs.append(spectra_df)

        # Merge spectral data from all files
        if exp_spectra_dfs:
            exp_spectra_df = pd.concat(exp_spectra_dfs, ignore_index=True)
            logger.info(f"Successfully extracted {len(exp_spectra_df)} experimental spectra")
            return exp_spectra_df
        else:
            logger.warning("No experimental spectral data found")
            return pd.DataFrame()

    @property
    def raw_predictions(self) -> pd.DataFrame:
        """Return retained fragments once per distinct request, before top-N selection."""
        if self._prediction is None:
            self.generate_features()
        assert self._prediction is not None
        return raw_predictions(self._prediction)

    def get_raw_predictions(self) -> pd.DataFrame:
        """
        Get the raw prediction results DataFrame from Koina.

        Returns
        -------
        pd.DataFrame
            Raw prediction results DataFrame.
        """
        return self.raw_predictions

    def save_raw_predictions(self, file_path: str, **kwargs) -> None:
        """
        Save the raw prediction results to a file.

        Parameters
        ----------
        file_path : str
            Path to save the file.
        **kwargs
            Other parameters passed to ``pandas.DataFrame.to_csv``.
        """
        if "index" not in kwargs:
            kwargs["index"] = False
        self.raw_predictions.to_csv(file_path, **kwargs)
        logger.info(f"Raw prediction results saved to: {file_path}")

    def _sort_spectrum_by_mz(
        self,
        mz: List[float],
        intensity: List[float],
        annotation: Optional[List[str]] = None,
    ) -> Tuple[np.ndarray, np.ndarray, Optional[np.ndarray]]:
        """
        Sort spectrum (m/z, intensity, and optionally annotation) by m/z values.

        Parameters
        ----------
        mz : list of float
            m/z values.
        intensity : list of float
            Intensity values.
        annotation : list of str, optional
            Fragment annotations.

        Returns
        -------
        tuple of (np.ndarray, np.ndarray, np.ndarray or None)
            Sorted m/z, intensity, and annotation arrays.
            If annotation is None, the third element will be None.
        """
        mz_array = np.array(mz)
        intensity_array = np.array(intensity)
        sorted_indices = np.argsort(mz_array)
        sorted_mz = mz_array[sorted_indices]
        sorted_intensity = intensity_array[sorted_indices]

        sorted_annotation = None
        if annotation is not None:
            annotation_array = np.array(annotation)
            sorted_annotation = annotation_array[sorted_indices]

        return sorted_mz, sorted_intensity, sorted_annotation

    def _align_spectra_all_peaks(
        self,
        exp_mz: List[float],
        exp_intensity: List[float],
        pred_mz: List[float],
        pred_intensity: List[float],
        pred_annotation: Optional[List[str]] = None,
    ) -> Tuple[np.ndarray, np.ndarray, np.ndarray, Dict]:
        """
        Align experimental and predicted spectra using ppm tolerance.

        Parameters
        ----------
        exp_mz : list of float
            Experimental m/z values.
        exp_intensity : list of float
            Experimental intensity values.
        pred_mz : list of float
            Predicted m/z values.
        pred_intensity : list of float
            Predicted intensity values.
        pred_annotation : list of str, optional
            Predicted fragment annotations.

        Returns
        -------
        tuple of (np.ndarray, np.ndarray, np.ndarray, dict)
            - Aligned experimental intensity vector
            - Predicted intensity vector
            - Matching index pairs as int array of shape (N, 2),
              where column 0 is pred_idx and column 1 is exp_idx (-1 = no match)
            - Additional info including original sorted arrays
        """
        # Sort both experimental and predicted spectra by m/z
        exp_mz_sorted, exp_intensity_sorted, _ = self._sort_spectrum_by_mz(exp_mz, exp_intensity)

        if pred_annotation is not None:
            pred_mz_sorted, pred_intensity_sorted, pred_annotation_sorted = (
                self._sort_spectrum_by_mz(pred_mz, pred_intensity, pred_annotation)
            )
        else:
            pred_mz_sorted, pred_intensity_sorted, pred_annotation_sorted = (
                self._sort_spectrum_by_mz(pred_mz, pred_intensity)
            )

        n_pred = len(pred_mz_sorted)
        aligned_pred_intensity = pred_intensity_sorted.copy()

        aligned_exp_intensity, matched_exp_indices = align_peaks(
            np.ascontiguousarray(exp_mz_sorted, dtype=np.float64),
            np.ascontiguousarray(exp_intensity_sorted, dtype=np.float64),
            np.ascontiguousarray(pred_mz_sorted, dtype=np.float64),
            self.tolerance_ppm,
        )

        matched_indices = np.empty((n_pred, 2), dtype=np.int64)
        matched_indices[:, 0] = np.arange(n_pred)
        matched_indices[:, 1] = matched_exp_indices

        additional_info = {
            "exp_mz_sorted": exp_mz_sorted,
            "exp_intensity_sorted": exp_intensity_sorted,
            "pred_mz_sorted": pred_mz_sorted,
            "pred_intensity_sorted": pred_intensity_sorted,
            "pred_annotation_sorted": pred_annotation_sorted,
        }

        return (
            aligned_exp_intensity,
            aligned_pred_intensity,
            matched_indices,
            additional_info,
        )

    def _get_top_peaks_vectors(
        self,
        aligned_exp_intensity: np.ndarray,
        aligned_pred_intensity: np.ndarray,
        matched_indices: np.ndarray,
        top_n: int,
    ) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        """
        Extract top N peaks based on predicted intensity for similarity calculation.

        Parameters
        ----------
        aligned_exp_intensity : np.ndarray
            Aligned experimental intensity vector.
        aligned_pred_intensity : np.ndarray
            Aligned predicted intensity vector.
        matched_indices : np.ndarray
            Matching index pairs, shape (N, 2).
        top_n : int
            Number of top peaks to extract.

        Returns
        -------
        tuple of (np.ndarray, np.ndarray, np.ndarray)
            - Top N experimental intensity vector
            - Top N predicted intensity vector
            - Top N matching index pairs, shape (top_n, 2)
        """
        num_peaks = min(top_n, len(aligned_pred_intensity))
        # Alignment already orders ions by ascending m/z. Preserve that order for ties.
        top_pred_indices = np.argsort(-aligned_pred_intensity, kind="stable")[:num_peaks]

        top_exp_intensity = aligned_exp_intensity[top_pred_indices]
        top_pred_intensity = aligned_pred_intensity[top_pred_indices]
        top_matched_indices = matched_indices[top_pred_indices]

        return top_exp_intensity, top_pred_intensity, top_matched_indices

    def _align_spectra(
        self,
        exp_mz: List[float],
        exp_intensity: List[float],
        pred_mz: List[float],
        pred_intensity: List[float],
        pred_annotation: Optional[List[str]] = None,
    ) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        """
        Align experimental and predicted spectra.

        This is a wrapper around _align_spectra_all_peaks and _get_top_peaks_vectors
        to maintain backward compatibility while using the improved algorithm.

        Parameters
        ----------
        exp_mz : list of float
            Experimental m/z values.
        exp_intensity : list of float
            Experimental intensity values.
        pred_mz : list of float
            Predicted m/z values.
        pred_intensity : list of float
            Predicted intensity values.
        pred_annotation : list of str, optional
            Predicted fragment annotations.

        Returns
        -------
        tuple of (np.ndarray, np.ndarray, np.ndarray)
            - Aligned experimental intensity vector
            - Predicted intensity vector
            - Matching index pairs as int array of shape (top_n, 2)

        Notes
        -----
        The method first aligns all peaks using _align_spectra_all_peaks, then
        extracts the top N peaks using _get_top_peaks_vectors for compatibility
        with existing code.
        """
        # First align all peaks
        all_exp_intensity, all_pred_intensity, all_matched_indices, additional_info = (
            self._align_spectra_all_peaks(
                exp_mz,
                exp_intensity,
                pred_mz,
                pred_intensity,
                pred_annotation,
            )
        )

        # Then get top N peaks for compatibility with existing code
        top_exp_intensity, top_pred_intensity, top_matched_indices = self._get_top_peaks_vectors(
            all_exp_intensity, all_pred_intensity, all_matched_indices, self.top_n
        )

        return top_exp_intensity, top_pred_intensity, top_matched_indices

    def _calculate_similarity_features(
        self, exp_vector: np.ndarray, pred_vector: np.ndarray
    ) -> Dict[str, float]:
        """
        Calculate all similarity features between experimental and predicted vectors.

        Uses a single numba-compiled function that computes all metrics in one
        pass, reusing shared intermediate values (L2 norms, sums, ranks).
        """
        (sa, cos, pear, spear, mse, ent, seen, not_seen) = compute_similarity_features(
            np.ascontiguousarray(exp_vector, dtype=np.float64),
            np.ascontiguousarray(pred_vector, dtype=np.float64),
        )
        return {
            "spectral_angle_similarity": sa,
            "cosine_similarity": cos,
            "pearson_correlation": pear,
            "spearman_correlation": spear,
            "mean_squared_error": mse,
            "unweighted_entropy_similarity": ent,
            "predicted_seen_nonzero": int(seen),
            "predicted_not_seen": int(not_seen),
        }

    def _generate_features(self) -> pd.DataFrame:
        """
        Generate spectral similarity features.

        Returns
        -------
        pd.DataFrame
            DataFrame containing generated features.
        """
        psm_df = self.df.copy()
        exp_spectra_df = self._extract_experimental_spectra()

        if exp_spectra_df.empty:
            raise ValueError("SpectralSimilarity could not extract experimental spectra.")

        psm_df = pd.merge(
            psm_df,
            exp_spectra_df,
            on=["scan", "mz_file_path", "charge"],
            how="left",
            validate="m:1",
        ).dropna(subset=["mz"])
        if len(psm_df) != len(self.df):
            raise ValueError(
                f"SpectralSimilarity expected {len(self.df)} PSM rows after matching "
                f"experimental spectra, but found {len(psm_df)}."
            )

        prediction, mapping = predict_candidates(self._predictor, self._precursors)
        request_ids = mapping.reindex(psm_df["spectrum_id"]).to_numpy()
        requests = prediction.precursor_df.set_index("precursor_idx").loc[request_ids]
        ranges = list(zip(requests["flat_frag_start_idx"], requests["flat_frag_stop_idx"]))
        fragments = prediction.fragment_df
        for field, target in (
            ("mz", "pred_mz"),
            ("intensity", "pred_intensity"),
            ("annotation", "annotation"),
        ):
            if field in fragments:
                values = fragments[field].to_numpy()
                psm_df[target] = [values[start:stop] for start, stop in ranges]

        n_rows = len(psm_df)
        logger.info(f"Matching experimental and predicted spectra for {n_rows} PSMs...")

        exp_mz_col = psm_df["mz"].values
        exp_int_col = psm_df["intensity"].values
        pred_mz_col = psm_df["pred_mz"].values
        pred_int_col = psm_df["pred_intensity"].values
        has_annotation = "annotation" in psm_df.columns
        pred_ann_col = psm_df["annotation"].values if has_annotation else None

        sa_arr = np.empty(n_rows, dtype=np.float64)
        cos_arr = np.empty(n_rows, dtype=np.float64)
        pear_arr = np.empty(n_rows, dtype=np.float64)
        spear_arr = np.empty(n_rows, dtype=np.float64)
        mse_arr = np.empty(n_rows, dtype=np.float64)
        ent_arr = np.empty(n_rows, dtype=np.float64)
        seen_arr = np.empty(n_rows, dtype=np.int64)
        not_seen_arr = np.empty(n_rows, dtype=np.int64)

        exp_vectors = [None] * n_rows
        pred_vectors = [None] * n_rows
        matched_indices_list = [None] * n_rows
        exp_top_vectors = [None] * n_rows
        pred_top_vectors = [None] * n_rows
        top_matched_list = [None] * n_rows
        exp_mz_sorted_list = [None] * n_rows
        exp_int_sorted_list = [None] * n_rows
        pred_mz_sorted_list = [None] * n_rows
        pred_int_sorted_list = [None] * n_rows
        pred_ann_sorted_list = [None] * n_rows if has_annotation else None

        for i in range(n_rows):
            pred_ann = pred_ann_col[i] if pred_ann_col is not None else None

            all_exp, all_pred, all_matched, info = self._align_spectra_all_peaks(
                exp_mz_col[i],
                exp_int_col[i],
                pred_mz_col[i],
                pred_int_col[i],
                pred_ann,
            )

            top_exp, top_pred, top_matched = self._get_top_peaks_vectors(
                all_exp,
                all_pred,
                all_matched,
                self.top_n,
            )

            (sa, cos, pear, spear, mse, ent, seen, not_seen) = compute_similarity_features(
                np.ascontiguousarray(top_exp, dtype=np.float64),
                np.ascontiguousarray(top_pred, dtype=np.float64),
            )
            sa_arr[i] = sa
            cos_arr[i] = cos
            pear_arr[i] = pear
            spear_arr[i] = spear
            mse_arr[i] = mse
            ent_arr[i] = ent
            seen_arr[i] = int(seen)
            not_seen_arr[i] = int(not_seen)

            exp_vectors[i] = all_exp
            pred_vectors[i] = all_pred
            matched_indices_list[i] = all_matched
            exp_top_vectors[i] = top_exp
            pred_top_vectors[i] = top_pred
            top_matched_list[i] = top_matched
            exp_mz_sorted_list[i] = info["exp_mz_sorted"]
            exp_int_sorted_list[i] = info["exp_intensity_sorted"]
            pred_mz_sorted_list[i] = info["pred_mz_sorted"]
            pred_int_sorted_list[i] = info["pred_intensity_sorted"]
            if pred_ann_sorted_list is not None:
                pred_ann_sorted_list[i] = info["pred_annotation_sorted"]

        psm_df = psm_df.reset_index(drop=True)
        psm_df["spectral_angle_similarity"] = sa_arr
        psm_df["cosine_similarity"] = cos_arr
        psm_df["pearson_correlation"] = pear_arr
        psm_df["spearman_correlation"] = spear_arr
        psm_df["mean_squared_error"] = mse_arr
        psm_df["unweighted_entropy_similarity"] = ent_arr
        psm_df["predicted_seen_nonzero"] = seen_arr
        psm_df["predicted_not_seen"] = not_seen_arr

        psm_df["exp_vector"] = exp_vectors
        psm_df["pred_vector"] = pred_vectors
        psm_df["matched_indices"] = matched_indices_list
        psm_df["exp_top_vector"] = exp_top_vectors
        psm_df["pred_top_vector"] = pred_top_vectors
        psm_df["top_matched_indices"] = top_matched_list
        psm_df["exp_mz_sorted"] = exp_mz_sorted_list
        psm_df["exp_intensity_sorted"] = exp_int_sorted_list
        psm_df["pred_mz_sorted"] = pred_mz_sorted_list
        psm_df["pred_intensity_sorted"] = pred_int_sorted_list
        if pred_ann_sorted_list is not None:
            psm_df["pred_annotation_sorted"] = pred_ann_sorted_list

        if not has_annotation:
            psm_df["annotation"] = None

        result_columns = [
            "mz_file_path",
            "spectrum_id",
            "scan",
            "peptide",
            "charge",
            "processed_peptide",
            "mz",
            "intensity",
            "pred_mz",
            "pred_intensity",
            "annotation",
            "exp_mz_sorted",
            "exp_intensity_sorted",
            "pred_mz_sorted",
            "pred_intensity_sorted",
            ("pred_annotation_sorted" if pred_ann_sorted_list is not None else None),
            "exp_vector",
            "pred_vector",
            "matched_indices",
            "exp_top_vector",
            "pred_top_vector",
            "top_matched_indices",
            "spectral_angle_similarity",
            "cosine_similarity",
            "pearson_correlation",
            "spearman_correlation",
            "mean_squared_error",
            "unweighted_entropy_similarity",
            "predicted_seen_nonzero",
            "predicted_not_seen",
        ]

        result_columns = [col for col in result_columns if col is not None]
        result_df = psm_df[result_columns]

        logger.info(
            f"Successfully generated spectral similarity features for {len(result_df)} PSMs"
        )
        self._prediction = prediction
        return result_df

    def generate_features(self) -> pd.DataFrame:
        """
        Public interface for generating spectral similarity features.

        Returns
        -------
        pd.DataFrame
            DataFrame containing the generated features.

        Notes
        -----
        This method is a wrapper around _generate_features that ensures
        the results are cached and only computed once.
        """
        if self.results is None:
            self.results = self._generate_features()
        return self.results[self.id_column + self.feature_columns]

    def get_full_data(self) -> pd.DataFrame:
        """
        Return the full DataFrame with all columns.

        Returns
        -------
        pd.DataFrame
            Full DataFrame with all columns.

        Notes
        -----
        This method returns the complete DataFrame including all intermediate
        results and raw data used in feature generation.
        """
        return self.results

    @staticmethod
    def _resolve_mzml_paths(psms, params):
        """Return ``<mzmlDir>/<run>.mzML`` for each PSM.

        ``params`` must contain ``mzmlDir`` and each PSM must contain ``run``.
        """
        import os

        mzml_dir = params.get("mzmlDir", None)
        if mzml_dir is None:
            raise ValueError("mzmlDir is required for SpectralSimilarity feature generator.")
        mz_file_paths = [os.path.join(mzml_dir, f"{run}.mzML") for run in psms.df["run"]]
        for mz_file_path in set(mz_file_paths):
            if not os.path.exists(mz_file_path):
                logger.error(f"mzML file not found: {mz_file_path}")

        return mz_file_paths

    @classmethod
    def from_config(cls, psms, config, params):
        mz_file_paths = cls._resolve_mzml_paths(psms, params)
        mod_dict = config.get("modificationMap", None)
        if mod_dict == {}:
            mod_dict = None

        model_type = params.get("model", None)
        if model_type is None:
            raise ValueError("Model type is required for SpectralSimilarity feature generator.")

        n = len(psms)
        collision_energy = params.get("collisionEnergy", None)
        instrument = params.get("instrument", None)
        fragmentation_type = params.get("fragmentationType", None)

        generator = cls(
            spectrum_ids=psms.df["psm_id"].tolist(),
            peptides=[
                to_proforma(sequence, mods, sites)
                for sequence, mods, sites in zip(
                    psms.df["sequence"], psms.df["mods"], psms.df["mod_sites"]
                )
            ],
            charges=psms.df["charge"].tolist(),
            scan_ids=psms.df["scan"].tolist(),
            mz_file_paths=mz_file_paths,
            model_type=model_type,
            collision_energies=[collision_energy] * n if collision_energy else None,
            instruments=[instrument] * n if instrument else None,
            fragmentation_types=[fragmentation_type] * n if fragmentation_type else None,
            remove_pre_nxt_aa=config["removePreNxtAA"],
            mod_dict=mod_dict,
            url=params.get("url"),
            ssl=params.get("ssl", True),
            top_n=params.get("numTopPeaks", 36),
            tolerance_ppm=params.get("tolerance", 20),
        )

        # Legacy substitutions can change the rendered peptidoform used for sharing.
        if mod_dict:
            generator._precursors["model_peptide"] = generator.df["processed_peptide"]
        generator._precursors["sequence"] = psms.df["sequence"].str.replace("U", "C").to_numpy()
        generator._precursors["mods"] = psms.df["mods"].to_numpy()
        generator._precursors["mod_sites"] = psms.df["mod_sites"].to_numpy()
        return generator

    def apply(self, psms):
        features = self.generate_features()
        features = features.rename(columns={"spectrum_id": "psm_id"})
        psms.add_features(
            features[["psm_id", *self.feature_columns]],
            on="psm_id",
            columns=self.feature_columns,
        )


feature_generator_factory.register_generator(
    "SpectralSimilarity", SpectralSimilarityFeatureGenerator
)
