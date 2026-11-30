"""Numeric limits, notation tables and shared configuration."""

import math
import sys
from enum import IntEnum

# The previous implementation used the last binary64 exponent whose power
# of ten does not overflow. Keep that boundary for existing layered values.
MAX_FLOAT_LOG = math.nextafter(math.log10(sys.float_info.max), -math.inf)
LOG10_2 = math.log10(2.0)
LN10 = math.log(10.0)
MAX_SIG = math.log10(2**53)
_DIRECT_LIMIT = float(2**53)
_DIRECT_MINIMUM = 1 / _DIRECT_LIMIT
SIGN_TABLE = {1: "+", -1: "-", 0: "0"}

MODES = {
    "none": 0,
    "normal": 1,
    "scientific": 2,
    "sci": 2,
    "standard": 3,
    "std": 3,
    "short_sci": 4,
    "mixed_sci": 4,
    "hyper_e": 5,
    "hypere": 5,
    "f": 6,
    "f_notation": 6,
}

T2 = ("Mc", "Mi")

T13 = ["", "Ce", "Du", "Tr", "Qa", "Qi", "Se", "Si", "Ot", "Ni"]
T12 = ["", "De", "Vt", "Tg", "qg", "Qg", "sg", "Sg", "Og", "Ng"]
T11_U = ["", "U", "D", "T", "Qd", "Qn", "Sx", "Sp", "Oc", "No"]
T11_K = ["K", "M", "B", "T", "Qd", "Qn", "Sx", "Sp", "Oc", "No"]

T2_UNIT = [
    (t2, 3 * (1000 ** unit) + 3)
    for t2, unit in zip(T2, range(len(T2), 0, -1))
]

_upper = 3 * (1000 ** (len(T2) + 1)) + 3
LOG10_UPPER = math.log10(_upper)

# Critical-section table retained from the original attachment.
# Source: break_eternity.js, https://github.com/Patashu/break_eternity.js/issues/22
# Upstream notice: Copyright (c) 2019 Timothy Stiles, MIT.
# https://github.com/Patashu/break_eternity.js/blob/master/LICENSE
CRITICAL_HEADERS = (1.7, 1.8, 1.9, 2, 2.5, math.e, 3, 4, 5, 6, 7, 8, 9, 10)

# Each row belongs to a base, sampled at heights 0.0 through 1.0.
CRITICAL_TETR_VALUES: list[list[float]] = [
  # Bases 1.7, 1.8, 1.9 and 2.5 use the two-grid Cauchy computation.
  # See research/fractional_cauchy.json for the grid comparison.
  [1, 1.075032564550476, 1.1480789874377457, 1.2195136752520448,
   1.2896746467443263, 1.3588715167193195, 1.427392109928379,
   1.4955080607050026, 1.563479669818352, 1.6315602311449706, 1.7],
  [1, 1.0801796117148947, 1.1592794301143776, 1.23771338473688,
   1.3158720033452416, 1.3941311250741735, 1.472859653666203,
   1.5524267321944252, 1.6332086594418616, 1.7155958340128938, 1.8],
  [1, 1.0848485327912514, 1.1695295441016524, 1.2545234644952072,
   1.3403044104645192, 1.4273509845536754, 1.5161568133117467,
   1.6072413304431994, 1.7011613027989667, 1.7985236274538452, 1.9],
  [
    # Base 2 (using http://myweb.astate.edu/wpaulsen/tetcalc/tetcalc.html )
    1,
    1.0891180521811202527,
    1.1789767925673958433,
    1.2701455431742086633,
    1.3632090180450091941,
    1.4587818160364217007,
    1.5575237916251418333,
    1.6601571006859253673,
    1.7674858188369780435,
    1.8804192098842727359,
    2,
  ],
  [1, 1.1062099029358758, 1.2174887924478484, 1.3350743121261988,
   1.4603982941855622, 1.5951489444067946, 1.7413509513208745,
   1.9014710060034306, 2.078559501154658, 2.2764442488021324, 2.5],
  [
    # Base E (using http://myweb.astate.edu/wpaulsen/tetcalc/tetcalc.html )
    1, #0.0
    1.1121114330934078681, #0.1
    1.2310389249316089299, #0.2
    1.3583836963111376089, #0.3
    1.4960519303993531879, #0.4
    1.6463542337511945810, #0.5
    1.8121385357018724464, #0.6
    1.9969713246183068478, #0.7
    2.2053895545527544330, #0.8
    2.4432574483385252544, #0.9
    math.e, #1.0
  ],
  [
    # Base 3
    1,
    1.1187738849693603,
    1.2464963939368214,
    1.38527004705667,
    1.5376664685821402,
    1.7068895236551784,
    1.897001227148399,
    2.1132403089001035,
    2.362480153784171,
    2.6539010333870774,
    3,
  ],
  [
    # Base 4
    1,
    1.1367350847096405,
    1.2889510672956703,
    1.4606478703324786,
    1.6570295196661111,
    1.8850062585672889,
    2.1539465047453485,
    2.476829779693097,
    2.872061932789197,
    3.3664204535587183,
    4,
  ],
  [
    # Base 5
    1,
    1.1494592900767588,
    1.319708228183931,
    1.5166291280087583,
    1.748171114438024,
    2.0253263297298045,
    2.3636668498288547,
    2.7858359149579424,
    3.3257226212448145,
    4.035730287722532,
    5,
  ],
  [
    # Base 6
    1,
    1.159225940787673,
    1.343712473580932,
    1.5611293155111927,
    1.8221199554561318,
    2.14183924486326,
    2.542468319282638,
    3.0574682501653316,
    3.7390572020926873,
    4.6719550537360774,
    6,
  ],
  [
    # Base 7
    1,
    1.1670905356972596,
    1.3632807444991446,
    1.5979222279405536,
    1.8842640123816674,
    2.2416069644878687,
    2.69893426559423,
    3.3012632110403577,
    4.121250340630164,
    5.281493033448316,
    7,
  ],
  [
    # Base 8
    1,
    1.1736630594087796,
    1.379783782386201,
    1.6292821855668218,
    1.9378971836180754,
    2.3289975651071977,
    2.8384347394720835,
    3.5232708454565906,
    4.478242031114584,
    5.868592169644505,
    8,
  ],
  [
    # Base 9
    1,
    1.1793017514670474,
    1.394054150657457,
    1.65664127441059,
    1.985170999970283,
    2.4069682290577457,
    2.9647310119960752,
    3.7278665320924946,
    4.814462547283592,
    6.436522247411611,
    9,
  ],
  [
    # Base 10 (using http://myweb.astate.edu/wpaulsen/tetcalc/tetcalc.html )
    1,
    1.1840100246247336579,
    1.4061375836156954169,
    1.6802272208863963918,
    2.026757028388618927,
    2.4770056063449647580,
    3.0805252717554819987,
    3.9191964192627283911,
    5.1351528408331864230,
    6.9899611795347148455,
    10,
  ],
]


class BNState(IntEnum):
    """Enumeration for BigNum state."""
    NORMAL = 0   # normal finite positive magnitude
    ZERO = 1
    NAN = 2
    INF = 3
    INVALID = 4


class BNConfig:
    """Compatibility settings for formatting and approximate floor division."""

    ENABLE_LOGGING = False
    DEBUG = False
    CARE_FLOAT_PRECISION = True
    USE_DECI_FLOORDIV = False
    EASY_REPR = False

    _settings = (
        "ENABLE_LOGGING", "DEBUG", "CARE_FLOAT_PRECISION",
        "USE_DECI_FLOORDIV", "EASY_REPR",
    )
    quick_map = {-1: False, 0: False, 1: True, 2: False, 3: False}

    @classmethod
    def get(cls, index: int) -> bool:
        if index not in cls.quick_map:
            return False
        return getattr(cls, cls._settings[index + 1])

    @classmethod
    def set(cls, index: int, value: bool) -> None:
        if index in cls.quick_map and type(value) is bool:
            cls.quick_map[index] = value
            setattr(cls, cls._settings[index + 1], value)
