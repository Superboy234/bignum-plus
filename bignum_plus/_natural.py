"""Fixed-precision approximation of Kneser's real base-e tetration."""

from __future__ import annotations

from decimal import (
    MAX_EMAX,
    MIN_EMIN,
    Context,
    Decimal,
    DivisionByZero,
    InvalidOperation,
    Overflow,
    ROUND_FLOOR,
    ROUND_HALF_EVEN,
    localcontext,
)


_WORK_CONTEXT = Context(
    prec=60,
    rounding=ROUND_HALF_EVEN,
    Emin=MIN_EMIN,
    Emax=MAX_EMAX,
    traps=[InvalidOperation, DivisionByZero, Overflow],
)
_RESULT_CONTEXT = _WORK_CONTEXT.copy()
_RESULT_CONTEXT.prec = 30
_HALF = Decimal("0.5")

# Base-e Taylor coefficients about zero computed with Sheldon Levenstein's
# kneser.gp, as posted by marraco on the Tetration Forum (2015).
# https://www.tetrationforum.org/showthread.php?tid=993
_TAYLOR = tuple(map(Decimal, (
    "1.000000000000000000000000000000000000000000000000000000000000000",
    "1.091767351258320991801384550027151644384731177193748032852736750",
    "0.2714832129016945953317066836235490061739872161990598817820694029",
    "0.2124532481762562843089676377409482685666305767555868534429427250",
    "0.06954037613998737372867423270746944766611954537384154515961000453",
    "0.04429195209047330440644034438551461331201912452396122603445409319",
    "0.01473674209638939115209628691553407087036283284802524310071901416",
    "0.008668781817225260366380392529639960019193562974233192587504340111",
    "0.002796479398385459694825991301149597269227881323260081302040577606",
    "0.001610631290584272072162645164026110049792896861436056957822790182",
    "0.0004899272314843773346986672258324787189179236966986597429129832332",
    "0.0002881810711540458113452640412964722721968311050442105340877181595",
    "8.009461253854333344427358300999263618841918537261023130790163984E-5",
    "5.029114179380540369459011462420351199253676250298573251465345775E-5",
    "1.218379034490009161619171109859335192564698424745403501454238589E-5",
    "8.665533667381574685245804554105291695042724874461047071879364312E-6",
    "1.687782319317538991789009317583785512852144820496380916395175482E-6",
    "1.493253248573492581066504431732751485456118359869377142782801855E-6",
    "1.987607642049274553198189794968196417348167228423221823766208771E-7",
    "2.608673560043263731645821608532933364457829738518570518951024854E-7",
    "1.470995414254190186141218818247639464249470033298457423356618453E-8",
    "4.683449732741350625509370993006576850859342869408936466444526422E-8",
    "-1.549241665546769521805465176448252112209562873661024180269440066E-9",
    "8.741510781350935912992558117122349583609707251224417742494147299E-9",
    "-1.125787310103062317575134515738378022835159203164294437887008675E-9",
    "1.707959267270728412565608778729726960430408931538582375779659881E-9",
    "-3.778583154922985176492143492500296036058409993500345462555638121E-10",
    "3.495778765110216317873145649935531461006488191616787742019992521E-10",
    "-1.053770123445001506629425792917061970255456556066414419570018689E-10",
    "7.459097147607505280732283202189701957070179874063753558099592924E-11",
    "-2.717598206577734869329877172492724299204938962536131010671806592E-11",
    "1.646076610661447130388508182175742339593708736967841194185926886E-11",
    "-6.741873152405052999147453463677312005415532501572568628993007553E-12",
    "3.725328723319468544317086960688595471124134410671562760851241992E-12",
    "-1.639087326793590223458207893420015494534981157084934821663605376E-12",
    "8.583638311358568060488665543255939724011799192373411667290837403E-13",
    "-3.943738739105384313579489883439749145625771519735734916959207765E-13",
    "2.002523128021887055893526704591127887891070857821009841312866823E-13",
    "-9.441962242924065023715111579990954292712006432497954997730218600E-14",
    "4.712054745849371340817414393412613311684787369946584046802094568E-14",
    "-2.256291882035597080043272706155245325625189406689252333379604487E-14",
    "1.115468850616536996293093710617388942901924987321949988173687870E-14",
    "-5.390745557016350491840931638954438791176540897408393713471988968E-15",
    "2.652158491516681872817207767927177972525297352287457523410538087E-15",
    "-1.288910765544553681933994492897094530731798239089453308045916388E-15",
    "6.326678501956660453007840302627916831673424077807564985330246473E-16",
    "-3.085457150492335988961833456292213681855982339566944345179362092E-16",
    "1.513176771782740527337006888790219839276363051364244735670911612E-16",
    "-7.396534137094751433579658688811828771999777094874553108587585999E-17",
    "3.626987671054187604858900781140139207944144420079830647639126832E-17",
    "-1.775725598676298403622157433145771025580236336491145640801940287E-17",
    "8.709879544396054644216187847273723532343829279009721890829235905E-18",
    "-4.269289282339156322311235369711703332985224326874010775539646161E-18",
    "2.095044162575528110270707271710047732715299297962567107013275560E-18",
    "-1.027883709282258792101512551665977860702273246084671587434733006E-18",
    "5.046824247438176461629463228342973276669090061957443080345413943E-19",
    "-2.478050595821552304759308268057851431159467131543548274881868429E-19",
    "1.217394203039331646009323993543125208245611419932029287538356629E-19",
    "-5.981648632303782947485566789252901875389559922820136772179247709E-20",
    "2.940264344513896261748193069655017265616156575476060556667439589E-20",
)))


def _horner(coefficients: tuple[Decimal, ...], x: Decimal) -> Decimal:
    result = coefficients[-1]
    for coefficient in reversed(coefficients[:-1]):
        result = result.fma(x, coefficient)
    return result


def _central_coefficients() -> tuple[tuple[Decimal, ...], Decimal, Decimal]:
    with localcontext(_WORK_CONTEXT):
        coefficients = list(_TAYLOR)
        derivative = tuple(index * coefficient for index, coefficient in enumerate(_TAYLOR) if index)
        lower = _horner(_TAYLOR, -_HALF)
        upper = lower.exp()
        value_difference = upper - _horner(_TAYLOR, _HALF)
        slope_difference = upper * _horner(derivative, -_HALF) - _horner(derivative, _HALF)

        # The correction x²(1 + 2x)²(a + bx) preserves the value and
        # slope at -1/2 and 0. At +1/2 it matches exp(T(-1/2)) and
        # exp(T(-1/2)) * T'(-1/2).
        b = slope_difference - 6 * value_difference
        a = value_difference - b / 2
        for index, correction in enumerate((a, 4 * a + b, 4 * a + 4 * b, 4 * b), start=2):
            coefficients[index] += correction
        return tuple(coefficients[1:]), lower, upper


_CENTRAL_DELTA, _CENTRAL_LOWER, _CENTRAL_UPPER = _central_coefficients()
with localcontext(_WORK_CONTEXT):
    _CENTRAL_DERIVATIVE = tuple(i * coefficient for i, coefficient in enumerate(_CENTRAL_DELTA, 1))


def _decimal_argument(value: Decimal | int | str, name: str) -> Decimal:
    if isinstance(value, bool) or not isinstance(value, (Decimal, int, str)):
        raise TypeError(f"{name} must be a Decimal, an integer or a decimal string")
    try:
        number = Decimal(value)
    except InvalidOperation as error:
        raise ValueError(f"{name} must be a finite decimal") from error
    if not number.is_finite():
        raise ValueError(f"{name} must be a finite decimal")
    return number


def _log1p(value: Decimal) -> Decimal:
    if abs(value) >= Decimal("1e-8"):
        return (1 + value).ln()

    # 2 * atanh(value / (2 + value)). Five terms leave relative
    # truncation error below 1e-83 for this range.
    ratio = value / (2 + value)
    squared = ratio * ratio
    series = Decimal(1) / 9
    for odd in (7, 5, 3, 1):
        series = series.fma(squared, Decimal(1) / odd)
    return 2 * ratio * series


def tetrate_e(height: Decimal | int | str) -> Decimal:
    """Approximate base-e tetration from 1 at a finite real height above -2.

    Returns a Decimal rounded to 30 significant digits. Accuracy depends on
    the height because each exponential amplifies the series error.
    Raises ValueError outside the finite real domain and OverflowError when
    the tower exceeds the Decimal range.
    """
    with localcontext(_WORK_CONTEXT):
        height = _decimal_argument(height, "height")
        if height <= -2:
            raise ValueError("height must exceed -2")
        if height >= 5:
            raise OverflowError("base-e tower exceeds the Decimal range")

        shift = int(height.to_integral_value(rounding=ROUND_FLOOR))
        if height >= shift + _HALF:
            shift += 1
        central_height = height - shift
        delta = central_height * _horner(_CENTRAL_DELTA, central_height)

        try:
            if shift < 0:
                result = _log1p(delta)
                if shift == -2:
                    result = result.ln()
            else:
                result = 1 + delta
                for _ in range(shift):
                    result = result.exp()
            with localcontext(_RESULT_CONTEXT):
                return +result
        except Overflow as error:
            raise OverflowError("base-e tower exceeds the Decimal range") from error


def _invert_central(delta: Decimal) -> Decimal:
    if not delta:
        return Decimal(0)
    # The corrected polynomial's derivative exceeds 1/2 on [-1/2, 1/2].
    # Scaling the interval by delta keeps the resolution near height 0.
    if delta > 0:
        lower, upper = Decimal(0), min(_HALF, 2 * delta)
    else:
        lower, upper = max(-_HALF, 2 * delta), Decimal(0)
    height = (lower + upper) / 2
    residual_limit = abs(delta) * Decimal("1e-42")
    for _ in range(160):
        residual = height * _horner(_CENTRAL_DELTA, height) - delta
        if abs(residual) <= residual_limit:
            return height
        if residual < 0:
            lower = height
        else:
            upper = height
        derivative = _horner(_CENTRAL_DERIVATIVE, height)
        candidate = height - residual / derivative
        height = candidate if lower < candidate < upper else (lower + upper) / 2
    return (lower + upper) / 2


def slog_e(value: Decimal | int | str) -> Decimal:
    """Invert the base-e approximation for a finite real value.

    Returns a Decimal rounded to 30 significant digits. Sufficiently negative
    values round to the limiting height -2.
    """
    with localcontext(_WORK_CONTEXT):
        value = _decimal_argument(value, "value")
        shift = 0
        while value < _CENTRAL_LOWER:
            value = value.exp()
            shift -= 1
        while value >= _CENTRAL_UPPER:
            value = value.ln()
            shift += 1

        result = shift + _invert_central(value - 1)
        with localcontext(_RESULT_CONTEXT):
            return +result
