# Python code for OperationJythonSeries
import os
import csv
import re
import math


# OUTPUT LOCATION

OUTPUT_FOLDER = (
    r"C:\Users\s2237098\OneDrive - University of Edinburgh"
    r"\PhD\Experiments\Thesis\AFM"
    r"\Live ctrl\F_cell1"
)

# MODEL SETTINGS

POISSON_RATIO = 0.5
ALPHA_FACE_DEG = 20.0
ELASTICITY_COEFFICIENT = 0.7453

MIN_ELASTICITY_CONTACT_POINTS = 3
MIN_ELASTICITY_INDENTATION_SPAN_M = 10.0e-9


# REQUIRED JYTHON FUNCTIONS

def requiredVersion():
    return VersionNumber(1, 0)


def registerResults():
    return [
        ("linear_slope", "Linear Slope"),
        (
            "bacterial_spring_constant",
            "Bacterial Spring Constant"
        ),
        ("youngs_modulus", "Young's Modulus"),
        (
            "linear_rmsd_custom",
            "Linear RMSD Custom"
        ),
        (
            "elasticity_rmsd_custom",
            "Elasticity RMSD Custom"
        ),
    ]


def registerParameters():
    return []


# PREVIOUS OPERATION ACCESS

def get_operation(
        data,
        operation_name):

    for result in data.results:

        try:

            if str(
                result.name
            ) == operation_name:

                return result

        except:
            pass

    return None


def get_number(
        operation,
        attribute_name):

    if operation is None:
        return None

    try:

        value = getattr(
            operation,
            attribute_name
        )

    except:
        return None

    try:

        text = str(
            value
        )

        if "JyNoResult" in text:
            return None

        if ": none" in text.lower():
            return None

    except:
        pass

    try:

        return float(
            value
        )

    except:
        return None


def get_model(
        operation,
        attribute_name):

    if operation is None:
        return None

    try:

        model = getattr(
            operation,
            attribute_name
        )

    except:
        return None

    try:

        text = str(
            model
        )

        if "JyNoResult" in text:
            return None

        if ": none" in text.lower():
            return None

    except:
        pass

    return model


def model_value(
        model,
        x):

    if model is None:
        return None

    try:

        return float(
            model.evaluate(
                x
            )
        )

    except:
        return None


# CURVE IDENTIFICATION

def get_curve_number(
        filename):

    match = re.search(
        r"_([0-9]+)\.jpk-qi-series$",
        filename
    )

    if match is None:
        return None

    # _00 = curve 1
    # _24 = curve 25

    return int(
        match.group(1)
    ) + 1


def get_load_values(
        data):

    position_index = None
    map_x = None
    map_y = None

    for result in data.results:

        try:

            if str(
                result.name
            ) != "load-result":

                continue

        except:
            continue

        try:

            position_index = int(
                result.position_index
            )

        except:
            pass

        try:

            map_x = float(
                result.x_position
            )

        except:
            pass

        try:

            map_y = float(
                result.y_position
            )

        except:
            pass

        break

    return (
        position_index,
        map_x,
        map_y
    )


# DATA HELPERS

def get_sorted_pairs(
        data):

    pairs = []

    count = min(
        len(
            data.xdata
        ),
        len(
            data.ydata
        )
    )

    for i in range(
        count
    ):

        try:

            x = float(
                data.xdata[i]
            )

            y = float(
                data.ydata[i]
            )

        except:
            continue

        try:

            if math.isnan(
                x
            ):
                continue

            if math.isnan(
                y
            ):
                continue

        except:
            pass

        pairs.append(
            (
                x,
                y
            )
        )

    pairs.sort(
        key=lambda p: p[0]
    )

    return pairs


def rms_from_residuals(
        residuals,
        fitted_parameters=0):

    # Linear RMS: N (fitted_parameters=0).
    # Elasticity RMS: N - 3 (E, contact point, baseline).
    count = len(residuals)
    degrees_of_freedom = count - fitted_parameters

    if degrees_of_freedom <= 0:
        return None

    total = 0.0

    for residual in residuals:

        total += (
            residual
            * residual
        )

    return math.sqrt(
        total / float(degrees_of_freedom)
    )


# BACTERIAL SPRING CONSTANT

def calculate_bacterial_spring_constant(
        slope):

    if slope is None:
        return None

    # kB = |s| (N/m), without a cantilever compliance correction.

    return abs(
        float(
            slope
        )
    )


# LINEAR FIT RANGE RECOVERY

def infer_linear_range(
        pairs,
        linear_model):

    if linear_model is None:
        return None

    N = len(
        pairs
    )

    if N < 3:
        return None

    all_y = []

    for x, y in pairs:

        all_y.append(
            y
        )

    y_scale = (
        max(
            all_y
        )
        - min(
            all_y
        )
    )

    if y_scale == 0.0:

        y_scale = (
            1.0e-12
        )

    sx = 0.0
    sy = 0.0
    sxx = 0.0
    sxy = 0.0

    best = None

    for n in range(
        1,
        N + 1
    ):

        x = pairs[
            n - 1
        ][0]

        y = pairs[
            n - 1
        ][1]

        sx += x
        sy += y

        sxx += (
            x * x
        )

        sxy += (
            x * y
        )

        if n < 3:
            continue

        denominator = (
            n * sxx
            - sx * sx
        )

        if denominator == 0.0:
            continue

        candidate_slope = (
            n * sxy
            - sx * sy
        ) / denominator

        candidate_intercept = (
            sy
            - candidate_slope
            * sx
        ) / float(
            n
        )

        x_low = (
            pairs[0][0]
        )

        x_high = (
            pairs[
                n - 1
            ][0]
        )

        target_low = model_value(
            linear_model,
            x_low
        )

        target_high = model_value(
            linear_model,
            x_high
        )

        if (
            target_low is None
            or target_high is None
        ):

            continue

        fitted_low = (
            candidate_slope
            * x_low
            + candidate_intercept
        )

        fitted_high = (
            candidate_slope
            * x_high
            + candidate_intercept
        )

        error_low = (
            fitted_low
            - target_low
        )

        error_high = (
            fitted_high
            - target_high
        )

        score = math.sqrt(
            error_low
            * error_low
            + error_high
            * error_high
        ) / y_scale

        if (
            best is None
            or score
            < best["score"]
        ):

            next_excluded = None

            if n < N:

                next_excluded = (
                    pairs[n][0]
                )

            best = {

                "score":
                    score,

                "T":
                    n,

                "xmin":
                    pairs[0][0],

                "xmax":
                    pairs[
                        n - 1
                    ][0],

                "next_excluded":
                    next_excluded,

                "pairs":
                    pairs[:n]
            }

    return best


# ELASTICITY FIT RANGE RECOVERY

def normalized_projection(
        residuals,
        derivative):

    numerator = 0.0
    residual_sum = 0.0
    derivative_sum = 0.0

    for i in range(
        len(
            residuals
        )
    ):

        r = residuals[i]
        d = derivative[i]

        numerator += (
            r * d
        )

        residual_sum += (
            r * r
        )

        derivative_sum += (
            d * d
        )

    if residual_sum == 0.0:
        return 0.0

    if derivative_sum == 0.0:
        return None

    return abs(
        numerator
        / math.sqrt(
            residual_sum
            * derivative_sum
        )
    )


def score_elasticity_candidate(
        pairs,
        start_index,
        young_modulus,
        contact_point,
        baseline):

    alpha = math.radians(
        ALPHA_FACE_DEG
    )

    geometry_factor = (

        ELASTICITY_COEFFICIENT

        / (
            1.0
            - POISSON_RATIO
            * POISSON_RATIO
        )

        * math.tan(
            alpha
        )
    )

    A = (
        geometry_factor
        * young_modulus
    )

    residuals = []

    derivative_baseline = []
    derivative_modulus = []
    derivative_contact = []

    indentation_point_count = 0
    maximum_indentation_delta = 0.0

    for i in range(
        start_index,
        len(
            pairs
        )
    ):

        x = pairs[i][0]
        y = pairs[i][1]

        delta = (
            contact_point
            - x
        )

        if delta > 0.0:

            indentation_point_count += 1

            if delta > maximum_indentation_delta:
                maximum_indentation_delta = delta

            predicted = (
                baseline
                + A
                * delta
                * delta
            )

            d_modulus = (
                delta
                * delta
            )

            d_contact = (
                2.0
                * A
                * delta
            )

        else:

            predicted = (
                baseline
            )

            d_modulus = 0.0
            d_contact = 0.0

        residual = (
            y
            - predicted
        )

        residuals.append(
            residual
        )

        derivative_baseline.append(
            1.0
        )

        derivative_modulus.append(
            d_modulus
        )

        derivative_contact.append(
            d_contact
        )

    T = len(
        residuals
    )

    if T < 10:
        return None

    if (
        indentation_point_count
        < MIN_ELASTICITY_CONTACT_POINTS
    ):
        return None

    if (
        maximum_indentation_delta
        < MIN_ELASTICITY_INDENTATION_SPAN_M
    ):
        return None

    score_baseline = normalized_projection(
        residuals,
        derivative_baseline
    )

    score_modulus = normalized_projection(
        residuals,
        derivative_modulus
    )

    score_contact = normalized_projection(
        residuals,
        derivative_contact
    )

    if (
        score_baseline is None
        or score_modulus is None
        or score_contact is None
    ):
        return None

    score = math.sqrt(

        score_baseline
        * score_baseline

        + score_modulus
        * score_modulus

        + score_contact
        * score_contact
    )

    return {

        "score":
            score,

        "T":
            T,

        "residuals":
            residuals
    }


def infer_elasticity_range(
        pairs,
        young_modulus,
        contact_point,
        baseline):

    best = None

    for i in range(
        len(
            pairs
        )
    ):

        result = score_elasticity_candidate(
            pairs,
            i,
            young_modulus,
            contact_point,
            baseline
        )

        if result is None:
            continue

        if (
            best is None
            or result["score"]
            < best["score"]
        ):

            previous_excluded = None

            if i > 0:

                previous_excluded = (
                    pairs[
                        i - 1
                    ][0]
                )

            best = {

                "score":
                    result["score"],

                "T":
                    result["T"],

                "xmin":
                    pairs[i][0],

                "xmax":
                    pairs[-1][0],

                "previous_excluded":
                    previous_excluded,

                "pairs":
                    pairs[i:]
            }

    return best


# CUSTOM RMS CALCULATIONS

def calculate_linear_rms(
        selected_pairs,
        linear_model):

    residuals = []

    for x, y in selected_pairs:

        predicted = model_value(
            linear_model,
            x
        )

        if predicted is None:
            continue

        residuals.append(
            y
            - predicted
        )

    return rms_from_residuals(
        residuals
    )


def calculate_elasticity_rms(
        selected_pairs,
        elasticity_model,
        contact_point):

    residuals = []

    contact_T = 0

    for x, y in selected_pairs:

        predicted = model_value(
            elasticity_model,
            x
        )

        if predicted is None:
            continue

        delta = (
            contact_point
            - x
        )

        if delta > 0.0:
            contact_T += 1

        residuals.append(
            y
            - predicted
        )

    return (
        rms_from_residuals(
            residuals,
            fitted_parameters=3
        ),
        contact_T
    )


# CONTACT POINT

def nearest_y_to_x(
        xdata,
        ydata,
        target_x):

    if target_x is None:
        return None

    best_distance = None
    best_y = None

    count = min(
        len(
            xdata
        ),
        len(
            ydata
        )
    )

    for i in range(
        count
    ):

        try:

            x = float(
                xdata[i]
            )

            y = float(
                ydata[i]
            )

        except:
            continue

        distance = abs(
            x
            - target_x
        )

        if (
            best_distance is None
            or distance
            < best_distance
        ):

            best_distance = (
                distance
            )

            best_y = y

    return best_y


# MAXIMUM INDENTATION

def maximum_indentation(
        xdata,
        ydata):

    best_x = None
    best_y = None

    count = min(
        len(
            xdata
        ),
        len(
            ydata
        )
    )

    for i in range(
        count
    ):

        try:

            x = float(
                xdata[i]
            )

            y = float(
                ydata[i]
            )

        except:
            continue

        if (
            best_x is None
            or x < best_x
        ):

            best_x = x
            best_y = y

    return (
        best_x,
        best_y
    )


# CSV HELPERS

def read_csv_rows(
        path):

    if not os.path.exists(
        path
    ):

        return []

    rows = []

    f = open(
        path,
        "rb"
    )

    try:

        reader = csv.DictReader(
            f
        )

        for row in reader:

            rows.append(
                row
            )

    finally:

        f.close()

    return rows


def clean_row_for_header(
        row,
        header):

    clean = {}

    for name in header:

        clean[name] = row.get(
            name,
            ""
        )

    return clean


def rewrite_csv(
        path,
        header,
        rows):

    temp_path = (
        path
        + ".tmp"
    )

    f = open(
        temp_path,
        "wb"
    )

    try:

        writer = csv.DictWriter(
            f,
            fieldnames=header
        )

        writer.writeheader()

        for row in rows:

            writer.writerow(
                clean_row_for_header(
                    row,
                    header
                )
            )

    finally:

        f.close()

    if os.path.exists(
        path
    ):

        os.remove(
            path
        )

    os.rename(
        temp_path,
        path
    )


# SUMMARY CSV

def update_summary(
        path,
        new_row):

    header = [

        "filename",
        "curve_number",
        "position_index",

        "map_x_position",
        "map_y_position",

        "linear_x_min_used_nm",
        "linear_x_max_used_nm",
        "linear_first_excluded_above_nm",
        "linear_T",
        "linear_range_score",

        "linear_slope_bruker_N_per_m",

        "bacterial_spring_constant_N_per_m",
        "bacterial_spring_constant_nN_per_um",

        "linear_model_x_slope_N_per_m",
        "linear_intercept_nN",
        "linear_rmsd_custom_pN",

        "elasticity_x_min_used_nm",
        "elasticity_x_max_used_nm",
        "elasticity_last_excluded_below_nm",
        "elasticity_T",
        "elasticity_contact_T",
        "elasticity_range_score",

        "youngs_modulus_MPa",

        "contact_point_x_nm",
        "contact_point_y_measured_nN",
        "contact_point_y_fit_nN",

        "elasticity_baseline_pN",
        "elasticity_rms_bruker_pN",
        "elasticity_rmsd_custom_pN",

        "max_indentation_x_nm",
        "max_indentation_y_nN"
    ]

    existing = read_csv_rows(
        path
    )

    rows = []

    for row in existing:

        if (
            row.get(
                "filename"
            )
            != new_row[
                "filename"
            ]
        ):

            rows.append(
                row
            )

    rows.append(
        new_row
    )

    def sort_key(
            row):

        try:

            curve_number = int(
                row.get(
                    "curve_number",
                    999999
                )
            )

        except:

            curve_number = (
                999999
            )

        return curve_number

    rows.sort(
        key=sort_key
    )

    rewrite_csv(
        path,
        header,
        rows
    )


# ONE FIT-POINT CSV PER CURVE

def save_fit_points_for_curve(
        path,
        filename,
        curve_number,
        position_index,
        xdata,
        ydata,
        linear_model,
        elasticity_model,
        linear_range,
        elasticity_range,
        contact_point):

    header = [

        "filename",
        "curve_number",
        "position_index",

        "point_number",

        "x_nm",
        "measured_y_nN",

        "linear_fit_used",
        "linear_fit_y_nN",

        "elasticity_fit_used",
        "elasticity_fit_y_nN",

        "indentation_delta_nm"
    ]

    rows = []

    linear_xmin = (
        linear_range[
            "xmin"
        ]
    )

    linear_xmax = (
        linear_range[
            "xmax"
        ]
    )

    elasticity_xmin = (
        elasticity_range[
            "xmin"
        ]
    )

    elasticity_xmax = (
        elasticity_range[
            "xmax"
        ]
    )

    count = min(
        len(
            xdata
        ),
        len(
            ydata
        )
    )

    for i in range(
        count
    ):

        try:

            x = float(
                xdata[i]
            )

            y = float(
                ydata[i]
            )

        except:

            continue

        linear_used = (
            x >= linear_xmin
            and x <= linear_xmax
        )

        elasticity_used = (
            x >= elasticity_xmin
            and x <= elasticity_xmax
        )

        linear_y = None
        elasticity_y = None
        delta_nm = None

        if linear_used:

            linear_y = model_value(
                linear_model,
                x
            )

        if elasticity_used:

            elasticity_y = model_value(
                elasticity_model,
                x
            )

            delta = (
                contact_point
                - x
            )

            if delta < 0.0:

                delta = 0.0

            delta_nm = (
                delta
                * 1.0e9
            )

        row = {

            "filename":
                filename,

            "curve_number":
                curve_number,

            "position_index":
                position_index,

            "point_number":
                i + 1,

            "x_nm":
                x * 1.0e9,

            "measured_y_nN":
                y * 1.0e9,

            "linear_fit_used":
                (
                    1
                    if linear_used
                    else 0
                ),

            "linear_fit_y_nN":
                (
                    ""
                    if linear_y is None
                    else linear_y
                    * 1.0e9
                ),

            "elasticity_fit_used":
                (
                    1
                    if elasticity_used
                    else 0
                ),

            "elasticity_fit_y_nN":
                (
                    ""
                    if elasticity_y is None
                    else elasticity_y
                    * 1.0e9
                ),

            "indentation_delta_nm":
                (
                    ""
                    if delta_nm is None
                    else delta_nm
                )
        }

        rows.append(
            row
        )

    rewrite_csv(
        path,
        header,
        rows
    )


# MAIN PROCESS

def process(
        data):

    print("")
    print(
        "=============================================="
    )
    print(
        "AFM CURVE SAVE STARTED"
    )
    print(
        "=============================================="
    )

    filename = str(
        data.fileName
    )

    # Ensure output folder exists

    if not os.path.exists(
        OUTPUT_FOLDER
    ):

        os.makedirs(
            OUTPUT_FOLDER
        )

    # Curve identity

    curve_number = get_curve_number(
        filename
    )

    (
        position_index,
        map_x,
        map_y
    ) = get_load_values(
        data
    )

    if curve_number is None:

        raise Exception(
            "Could not determine curve number from filename."
        )

    if position_index is None:

        raise Exception(
            "Could not determine Bruker position_index."
        )

    # Output files

    summary_path = os.path.join(
        OUTPUT_FOLDER,
        "AFM_jython_summary.csv"
    )

    fit_points_filename = (

        "AFM_fit_points_curve_%02d_position_%d.csv"

        % (
            curve_number,
            position_index
        )
    )

    fit_points_path = os.path.join(
        OUTPUT_FOLDER,
        fit_points_filename
    )

    # Fit operations

    linear_operation = get_operation(
        data,
        "operation-linear-fit"
    )

    elasticity_operation = get_operation(
        data,
        "operation-elasticity-fit"
    )

    linear_model = get_model(
        linear_operation,
        "fit_model"
    )

    elasticity_model = get_model(
        elasticity_operation,
        "elasticity_model"
    )

    if linear_model is None:

        raise Exception(
            "Linear Fit has no valid fitted model."
        )

    if elasticity_model is None:

        raise Exception(
            "Elasticity Fit has no valid fitted model."
        )

    # Bruker fit results

    linear_slope_bruker = get_number(
        linear_operation,
        "slope"
    )

    young_modulus = get_number(
        elasticity_operation,
        "young_modulus"
    )

    contact_point = get_number(
        elasticity_operation,
        "contact_point"
    )

    baseline = get_number(
        elasticity_operation,
        "baseline"
    )

    bruker_elasticity_rms = get_number(
        elasticity_operation,
        "residual_rms"
    )

    if (
        young_modulus is None
        or contact_point is None
        or baseline is None
    ):

        raise Exception(
            "Elasticity Fit is missing Young modulus, contact point, or baseline."
        )

    # Bacterial spring constant

    bacterial_spring_constant = (
        calculate_bacterial_spring_constant(
            linear_slope_bruker
        )
    )

    # Sort measured data

    pairs = get_sorted_pairs(
        data
    )

    if len(
        pairs
    ) == 0:

        raise Exception(
            "No valid curve data found."
        )

    # Recover Linear Fit range

    linear_range = infer_linear_range(
        pairs,
        linear_model
    )

    if linear_range is None:

        raise Exception(
            "Could not recover Linear Fit range."
        )

    # Recover Elasticity Fit range

    elasticity_range = infer_elasticity_range(
        pairs,
        young_modulus,
        contact_point,
        baseline
    )

    if elasticity_range is None:

        raise Exception(
            "Could not recover Elasticity Fit range."
        )

    # Linear intercept and X slope

    linear_intercept = model_value(
        linear_model,
        0.0
    )

    linear_model_x_slope = None

    y0 = model_value(
        linear_model,
        0.0
    )

    y1 = model_value(
        linear_model,
        1.0e-9
    )

    if (
        y0 is not None
        and y1 is not None
    ):

        linear_model_x_slope = (
            y1
            - y0
        ) / 1.0e-9

    # Custom RMS values

    linear_rms = calculate_linear_rms(
        linear_range[
            "pairs"
        ],
        linear_model
    )

    (
        elasticity_rms,
        elasticity_contact_T
    ) = calculate_elasticity_rms(

        elasticity_range[
            "pairs"
        ],

        elasticity_model,
        contact_point
    )

    # Contact point Y values

    contact_y_measured = nearest_y_to_x(
        data.xdata,
        data.ydata,
        contact_point
    )

    contact_y_fit = model_value(
        elasticity_model,
        contact_point
    )

    # Maximum indentation

    (
        max_indentation_x,
        max_indentation_y
    ) = maximum_indentation(
        data.xdata,
        data.ydata
    )

    # Summary row

    summary_row = {

        "filename":
            filename,

        "curve_number":
            curve_number,

        "position_index":
            position_index,

        "map_x_position":
            map_x,

        "map_y_position":
            map_y,

        "linear_x_min_used_nm":
            linear_range[
                "xmin"
            ] * 1.0e9,

        "linear_x_max_used_nm":
            linear_range[
                "xmax"
            ] * 1.0e9,

        "linear_first_excluded_above_nm":
            (
                ""
                if linear_range[
                    "next_excluded"
                ] is None

                else linear_range[
                    "next_excluded"
                ] * 1.0e9
            ),

        "linear_T":
            linear_range[
                "T"
            ],

        "linear_range_score":
            linear_range[
                "score"
            ],

        "linear_slope_bruker_N_per_m":
            (
                ""
                if linear_slope_bruker is None
                else linear_slope_bruker
            ),

        "bacterial_spring_constant_N_per_m":
            (
                ""
                if bacterial_spring_constant is None
                else bacterial_spring_constant
            ),

        "bacterial_spring_constant_nN_per_um":
            (
                ""
                if bacterial_spring_constant is None
                else bacterial_spring_constant
                * 1000.0
            ),

        "linear_model_x_slope_N_per_m":
            (
                ""
                if linear_model_x_slope is None
                else linear_model_x_slope
            ),

        "linear_intercept_nN":
            (
                ""
                if linear_intercept is None
                else linear_intercept
                * 1.0e9
            ),

        "linear_rmsd_custom_pN":
            (
                ""
                if linear_rms is None
                else linear_rms
                * 1.0e12
            ),

        "elasticity_x_min_used_nm":
            elasticity_range[
                "xmin"
            ] * 1.0e9,

        "elasticity_x_max_used_nm":
            elasticity_range[
                "xmax"
            ] * 1.0e9,

        "elasticity_last_excluded_below_nm":
            (
                ""
                if elasticity_range[
                    "previous_excluded"
                ] is None

                else elasticity_range[
                    "previous_excluded"
                ] * 1.0e9
            ),

        "elasticity_T":
            elasticity_range[
                "T"
            ],

        "elasticity_contact_T":
            elasticity_contact_T,

        "elasticity_range_score":
            elasticity_range[
                "score"
            ],

        "youngs_modulus_MPa":
            young_modulus
            * 1.0e-6,

        "contact_point_x_nm":
            contact_point
            * 1.0e9,

        "contact_point_y_measured_nN":
            (
                ""
                if contact_y_measured is None
                else contact_y_measured
                * 1.0e9
            ),

        "contact_point_y_fit_nN":
            (
                ""
                if contact_y_fit is None
                else contact_y_fit
                * 1.0e9
            ),

        "elasticity_baseline_pN":
            baseline
            * 1.0e12,

        "elasticity_rms_bruker_pN":
            (
                ""
                if bruker_elasticity_rms is None
                else bruker_elasticity_rms
                * 1.0e12
            ),

        "elasticity_rmsd_custom_pN":
            (
                ""
                if elasticity_rms is None
                else elasticity_rms
                * 1.0e12
            ),

        "max_indentation_x_nm":
            (
                ""
                if max_indentation_x is None
                else max_indentation_x
                * 1.0e9
            ),

        "max_indentation_y_nN":
            (
                ""
                if max_indentation_y is None
                else max_indentation_y
                * 1.0e9
            )
    }

    # Save files

    try:

        update_summary(
            summary_path,
            summary_row
        )

        save_fit_points_for_curve(
            fit_points_path,
            filename,
            curve_number,
            position_index,
            data.xdata,
            data.ydata,
            linear_model,
            elasticity_model,
            linear_range,
            elasticity_range,
            contact_point
        )

    except Exception, e:

        print("")
        print(
            "CSV WRITE ERROR"
        )

        print(
            e
        )

        print("")
        print(
            "Close the CSV file in Excel and run the Jython operation again."
        )

        raise

    # Console output

    print("")
    print(
        "CURVE NUMBER:",
        curve_number
    )

    print(
        "POSITION INDEX:",
        position_index
    )

    print("")
    print(
        "LINEAR FIT"
    )

    print(
        "First included X:",
        linear_range[
            "xmin"
        ] * 1.0e9,
        "nm"
    )

    print(
        "Last included X:",
        linear_range[
            "xmax"
        ] * 1.0e9,
        "nm"
    )

    print(
        "T:",
        linear_range[
            "T"
        ]
    )

    print(
        "Slope:",
        linear_slope_bruker,
        "N/m"
    )

    print(
        "Bacterial spring constant:",
        (
            None
            if bacterial_spring_constant is None
            else bacterial_spring_constant
        ),
        "N/m"
    )

    print(
        "Bacterial spring constant:",
        (
            None
            if bacterial_spring_constant is None
            else bacterial_spring_constant
            * 1000.0
        ),
        "nN/um"
    )

    print(
        "Custom RMSD:",
        (
            None
            if linear_rms is None
            else linear_rms
            * 1.0e12
        ),
        "pN"
    )

    print("")
    print(
        "ELASTICITY FIT"
    )

    print(
        "First included X:",
        elasticity_range[
            "xmin"
        ] * 1.0e9,
        "nm"
    )

    print(
        "Last included X:",
        elasticity_range[
            "xmax"
        ] * 1.0e9,
        "nm"
    )

    print(
        "T:",
        elasticity_range[
            "T"
        ]
    )

    print(
        "Contact T:",
        elasticity_contact_T
    )

    print(
        "Young modulus:",
        young_modulus
        * 1.0e-6,
        "MPa"
    )

    print(
        "Bruker RMS:",
        (
            None
            if bruker_elasticity_rms is None
            else bruker_elasticity_rms
            * 1.0e12
        ),
        "pN"
    )

    print(
        "Custom RMSD:",
        (
            None
            if elasticity_rms is None
            else elasticity_rms
            * 1.0e12
        ),
        "pN"
    )

    print("")
    print(
        "SUMMARY CSV:",
        summary_path
    )

    print(
        "CURVE FIT POINT CSV:",
        fit_points_path
    )

    print("")
    print(
        "=============================================="
    )
    print(
        "CURVE SAVED"
    )
    print(
        "=============================================="
    )

    # Values shown in Jython Results panel

    slope_display = float(
        "nan"
    )

    bacterial_spring_display = float(
        "nan"
    )

    modulus_display = float(
        "nan"
    )

    linear_rms_display = float(
        "nan"
    )

    elasticity_rms_display = float(
        "nan"
    )

    if linear_slope_bruker is not None:

        slope_display = (
            linear_slope_bruker
        )

    if bacterial_spring_constant is not None:

        bacterial_spring_display = (
            bacterial_spring_constant
        )

    if young_modulus is not None:

        modulus_display = (
            young_modulus
        )

    if linear_rms is not None:

        linear_rms_display = (
            linear_rms
        )

    if elasticity_rms is not None:

        elasticity_rms_display = (
            elasticity_rms
        )

    results = {

        "linear_slope":
            (
                slope_display,
                "N/m"
            ),

        "bacterial_spring_constant":
            (
                bacterial_spring_display,
                "N/m"
            ),

        "youngs_modulus":
            (
                modulus_display,
                "Pa"
            ),

        "linear_rmsd_custom":
            (
                linear_rms_display,
                "N"
            ),

        "elasticity_rmsd_custom":
            (
                elasticity_rms_display,
                "N"
            )
    }

    return data.create(
        results=results,
        segment_data=(
            data.xdata,
            data.ydata
        )
    )
