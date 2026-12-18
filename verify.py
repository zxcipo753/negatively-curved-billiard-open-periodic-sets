#!/usr/bin/env python3
"""Checks for periodic billiards in negative curvature (Python 3.8+, standard library).

Run: python3 verify.py --q 2 3 4 5 6 16 --grid 3
The estimates in the accompanying preprint cover the continuum. The numerical
shooting test does not use the Abel identity, a prescribed oscillator phase
advance, or a reset of the separation constant. The only impact update is
specular reflection. Guards and slit brackets sample panel endpoints only.
Fixed precision limits the usable periods; the fixed Abel quadratures test
only launch energies. A failure raises an exception even under python -O.
"""

import argparse
from decimal import Decimal, getcontext
from fractions import Fraction
from functools import lru_cache


getcontext().prec = 42
PI = Decimal('3.1415926535897932384626433832795028841971693993751')
TWO_OVER_PI = 2 / PI
ZERO = Decimal(0)
ONE = Decimal(1)
ATAN_COEFF = tuple(ONE / (2 * index + 1) for index in reversed(range(25)))


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def sin_cos(angle):
    sine, cosine = angle, ONE
    term_sin, term_cos = angle, ONE
    factor = -angle * angle
    for order in range(2, 100, 2):
        term_cos *= factor / (order * (order - 1))
        term_sin *= factor / (order * (order + 1))
        sine += term_sin
        cosine += term_cos
        if abs(term_cos) + abs(term_sin) < Decimal('1e-44'):
            break
    return sine, cosine


def atan_ratio(square):
    """atan(sqrt(square))/sqrt(square), for 0 <= square <= 1/50."""
    result = ZERO
    for coefficient in ATAN_COEFF:
        result = coefficient - square * result
    return result


def atan(value):
    multiplier = 1
    while abs(value) > Decimal('0.125'):
        value /= 1 + (1 + value * value).sqrt()
        multiplier *= 2
    return multiplier * value * atan_ratio(value * value)


def gauss_rule(order=24):
    """Gauss-Legendre nodes and weights on [-1,1] for independent integrals."""
    for index in range(order // 2):
        root = sin_cos(PI * (4 * index + 3) / (4 * order + 2))[1]
        for _iteration in range(12):
            prev, poly = ONE, root
            for degree in range(2, order + 1):
                prev, poly = poly, ((2 * degree - 1) * root * poly - (degree - 1) * prev) / degree
            derivative = order * (prev - root * poly) / (1 - root * root)
            shift = poly / derivative
            root -= shift
            if abs(shift) < Decimal('1e-39'):
                break
        check(abs(shift) < Decimal('1e-39'), 'Legendre root did not converge')
        weight = 2 / ((1 - root * root) * derivative * derivative)
        yield -root, weight
        yield root, weight


GAUSS = tuple(gauss_rule())


def integral(function, start, stop):
    midpoint, width = (start + stop) / 2, (stop - start) / 2
    return width * sum(weight * function(midpoint + width * node) for node, weight in GAUSS)


def knots(limit, subdivisions):
    points = [ZERO]
    while points[-1] < limit:
        start = points[-1]
        stop = min(limit, max(ONE, 2 * start))
        points.extend(start + (stop - start) * index / subdivisions for index in range(1, subdivisions))
        points.append(stop)
    return points


def vertical_integral(function, limit):
    points = knots(limit, 2)
    return sum(integral(function, start, stop) for start, stop in zip(points, points[1:]))


def certificate(scale, limit, power):
    """Check the parameter choices and rational majorants from Section 3."""
    check(scale >= 2 and limit == 2 * scale ** 2, 'expected k >= 2 and U = 2 k^2')
    check(power == 32 * limit, 'expected obstacle power n = 32 U')
    obstacle = Fraction(32 * scale, 32 * scale + power) + Fraction(8 * limit, 8 * limit + power)
    check(obstacle <= Fraction(2, 5), 'obstacle majorant exceeds 2/5')
    delta = Fraction(1, limit ** 2)
    vmax = Fraction(1, 16 * scale ** 2)
    strip = delta + (delta + 4 * vmax + (25 + 50 * vmax) / (9 * scale ** 2)) / (1 - vmax) ** 3
    collar = delta + 20 * Fraction(2, limit) ** 4
    bound = max(strip, collar)
    check(bound < Fraction(7, 2 * scale ** 2) < 1, 'K < 0 not certified')
    return bound


class Table:
    def __init__(self, period, subdivisions, stretch=ONE):
        self.period = period
        self.scale = period if period == 2 or period % 2 else period // 2
        self.horizontal_scale = self.scale * stretch
        limit = 2 * self.scale ** 2
        self.limit = Decimal(limit)
        self.lam = 1 - ONE / limit ** 2
        check(self.lam < ONE, f'lambda rounded to 1 at {getcontext().prec}-digit precision; use a smaller period')
        self.beta = ONE / (8 * self.scale)
        self.power = 32 * limit
        self.radius = self.beta / 256 if period == 2 or period % 2 else ZERO
        self.slit = self.beta / 10
        self.wall = vertical_integral(self.dy, self.limit)
        self.obstacle_x = PI - self.beta
        self.obstacle_y = vertical_integral(self.dy, 3 * self.limit / 4)
        positive = knots(self.limit, subdivisions)
        if self.radius:
            positive = sorted(set(positive + [2 * self.radius]))
        self.path = positive[::-1] + [-value for value in positive[1:]]

    @lru_cache(maxsize=32768)
    def dy(self, vertical):
        square = vertical * vertical
        return ONE / ((1 + square) * (1 + self.lam * square)).sqrt()

    def profile(self, cosine):
        root = (1 - self.lam * cosine * cosine).sqrt()
        return (1 - TWO_OVER_PI * atan(cosine / root)) / root

    def curvature(self, cosine, vertical):
        squared = cosine * cosine
        potential = 1 - squared
        root_sq = 1 - self.lam * squared
        profile = self.profile(cosine)
        derivative = (self.lam * cosine * profile - TWO_OVER_PI / (root_sq + squared)) / root_sq
        first_sq = 4 * potential * squared / (self.horizontal_scale * profile) ** 2
        second = 2 * (2 * squared - 1 + potential * cosine * derivative / profile) / (self.horizontal_scale * profile) ** 2
        square = vertical * vertical
        conformal = squared + square
        grad_sq = 4 * square * (1 + square) * (1 + self.lam * square)
        hessian = 2 + 4 * (1 + self.lam) * square + 6 * self.lam * square ** 2
        return (grad_sq + first_sq - conformal * (hessian - second)) / (2 * conformal ** 3)

    def curvature_residual(self, angle, vertical):
        """Difference the log-conformal factor in the original (theta,u) chart."""
        def second(function, jacobian, point, step):
            forward = (function(point + step) - function(point)) / jacobian(point + step / 2)
            backward = (function(point) - function(point - step)) / jacobian(point - step / 2)
            return (forward - backward) / (step ** 2 * jacobian(point))

        cosine = sin_cos(angle)[1]
        step = Decimal('1e-9')
        horizontal = second(lambda coord: (sin_cos(coord)[1] ** 2 + vertical ** 2).ln(),
                            lambda coord: self.horizontal_scale * self.profile(sin_cos(coord)[1]), angle, step)
        upright = second(lambda coord: (cosine ** 2 + coord ** 2).ln(), self.dy,
                         vertical, step * max(ONE, vertical))
        direct = -(horizontal + upright) / (2 * (cosine ** 2 + vertical ** 2))
        return abs(direct - self.curvature(cosine, vertical))

    def check_geometry(self):
        """Sample the closed majorizing regions and test variation on the retained column."""
        check(self.horizontal_scale == self.scale, 'certificate does not cover the detuned control')
        bound = certificate(self.scale, int(self.limit), self.power)
        corner = ((PI - 2 * self.beta) / self.obstacle_x) ** self.power
        corner += (vertical_integral(self.dy, self.limit / 2) / self.obstacle_y) ** self.power
        check(corner < 1 and self.obstacle_y < self.wall, 'bad obstacle geometry')
        edge = sin_cos(2 * self.beta)[1]
        values = []
        for index in range(33):
            height = self.limit * index / 32
            values.extend(self.curvature(1 - (1 - edge) * offset / 12, height) for offset in range(13))
            if height >= self.limit / 2:
                values.extend(self.curvature(ONE - Decimal(offset) / 32, height) for offset in range(65))
            if 0 < index < 24:
                relative = vertical_integral(self.dy, height) / self.obstacle_y
                angle = PI - self.obstacle_x * (1 - relative ** self.power) ** (ONE / self.power)
                values.append(self.curvature(sin_cos(angle)[1], height))
        check(max(values) < 0, 'nonnegative curvature in majorizing-region sample')
        check(max(abs(1 + value) for value in values) <= Decimal(bound.numerator) / bound.denominator,
              'curvature sample outside certified bound')
        column_drop = self.curvature(ONE, self.limit / 2) - self.curvature(ONE, self.limit)
        check(column_drop > 0, 'curvature did not decrease along the retained column')
        residual = max(self.curvature_residual(angle, height)
                       for angle in (ZERO, self.beta, 2 * self.beta, PI / 2, 3 * PI / 4, PI)
                       for height in (ZERO, self.limit / 2, self.limit) if height or angle <= 2 * self.beta)
        check(residual < Decimal('1e-12'), 'independent curvature difference failed')
        return bound, min(values), max(values), column_drop, residual

    def abel_defect(self, energy):
        check((self.beta / 4) ** 2 < energy < (self.beta / 2) ** 2,
              'fixed Abel quadrature is restricted to the launch window')

        def phase_density(phase):
            cosine = (1 - energy * sin_cos(phase)[0] ** 2).sqrt()
            return self.horizontal_scale * self.profile(cosine) / cosine

        half = 2 * integral(phase_density, ZERO, PI / 2)
        crossing = 2 * vertical_integral(lambda coord: self.dy(coord) / (1 + coord ** 2 - energy).sqrt(), self.limit)
        return abs(half - self.scale * crossing)

    def launch(self, amplitude, phase):
        sine, cosine = sin_cos(phase)
        horizontal = amplitude * sine
        angle = atan(horizontal / (1 - horizontal ** 2).sqrt())
        position = self.horizontal_scale * integral(lambda value: self.profile(sin_cos(value)[1]), ZERO, angle)
        normal = -(1 + self.limit ** 2 - amplitude ** 2).sqrt()
        return horizontal, amplitude * cosine, normal, position, self.wall, ZERO

    def rhs(self, vertical, state):
        """Hamilton equations with u as independent variable; h=sin(theta)."""
        horizontal, tangent, normal = state[:3]
        squared = 1 - horizontal * horizontal
        ratio = ONE / squared - self.lam
        check(0 <= ratio <= Decimal('0.02'), 'left central series domain')
        speed = squared / (self.horizontal_scale * TWO_OVER_PI * atan_ratio(ratio))
        height_rate = self.dy(vertical)
        time_rate = height_rate / normal
        phase_rate = speed * time_rate
        return (tangent * phase_rate, -horizontal * phase_rate, vertical / normal,
                tangent * time_rate, height_rate, (squared + vertical * vertical) * time_rate)

    def length(self):
        root = self.lam.sqrt()
        return 2 * self.period * (self.limit * (1 + root)).ln() / root


def extrapolation(order):
    counts = range(2, 2 * order + 1, 2)
    for count in counts:
        weight = ONE
        for other in counts:
            if count != other:
                weight *= Decimal(count ** 2) / (count ** 2 - other ** 2)
        yield count, weight


def advance(rhs, start, stop, state, rule):
    """Smoothed modified midpoint, extrapolated to zero squared step size."""
    result = [ZERO] * len(state)
    initial = rhs(start, state)
    for count, weight in rule:
        step = (stop - start) / count
        older = state
        current = tuple(value + step * rate for value, rate in zip(state, initial))
        for index in range(1, count):
            slope = rhs(start + index * step, current)
            older, current = current, tuple(value + 2 * step * rate for value, rate in zip(older, slope))
        slope = rhs(stop, current)
        result = [total + weight * (prev + value + step * rate) / 2
                  for total, prev, value, rate in zip(result, older, current, slope)]
    return tuple(result)


def distance(state, sheet, target):
    return max(abs(sheet - target[-1]), *(abs(actual - expected) for actual, expected in zip(state[:5], target[:5])))


def brackets_slit(previous, current, center):
    """Test a strict sign change above the disk band, not monotonicity within the panel."""
    before, after = previous[3] - center, current[3] - center
    check(before != 0 and after != 0, 'ambiguous slit contact at a mesh node; change --subdivisions')
    if before * after > 0:
        return False
    displacement = after - before
    check(previous[1] * displacement > 0 and current[1] * displacement > 0,
          'endpoint momenta disagree with slit bracket direction')
    return True


def shoot(table, amplitude, phase, rule):
    """Follow the prescribed wall itinerary with sampled guards, not a first-hit solver."""
    state = table.launch(amplitude, phase)
    horizontal, tangent, normal, position, height, _ = state
    targets = [(horizontal, tangent, normal, position, height, 0)]
    if table.period % 2:
        targets.append((-horizontal, -tangent, -normal, -position, -height, 0))
    if table.period == 2:
        targets.append((-horizontal, -tangent, normal, -position, height, 1))
    sheet, brackets = 0, []
    early, defect, incidence = Decimal('Infinity'), ZERO, ONE
    centers = (-table.slit, table.slit) if table.period == 2 else (ZERO,)
    for leg in range(table.period):
        path = table.path if leg % 2 == 0 else table.path[::-1]
        for start, stop in zip(path, path[1:]):
            previous = state
            state = advance(table.rhs, start, stop, previous, rule)
            horizontal, tangent, normal, position, height, length = state
            conformal = 1 + stop * stop - horizontal ** 2
            defect = max(defect, abs(tangent ** 2 + normal ** 2 - conformal),
                         abs(tangent ** 2 + horizontal ** 2 - amplitude ** 2))
            check(normal * (stop - start) > 0 and length > previous[5], 'sampled direction or time guard failed')
            check(2 * abs(horizontal) < table.beta, 'sampled superellipse guard failed')
            if table.radius and max(abs(start), abs(stop)) <= 2 * table.radius:
                for center in centers:
                    check((position - center) * (previous[3] - center) > 0 and
                          min(abs(position - center), abs(previous[3] - center)) > table.radius,
                          'sampled disk clearance failed')
            elif table.radius:
                check(min(abs(height), abs(previous[4])) > table.radius, 'sampled disk height guard failed')
            if table.period == 2 and min(start, stop) >= 2 * table.radius:
                for center in centers:
                    if brackets_slit(previous, state, center):
                        brackets.append((leg, center))
                        sheet ^= 1
        defect = max(defect, abs(height - (table.wall if leg % 2 else -table.wall)))
        incidence = min(incidence, abs(normal) / conformal.sqrt())
        state = horizontal, tangent, -normal, position, height, length
        if leg + 1 < table.period:
            early = min(early, *(distance(state, sheet, target) for target in targets))
    if table.period == 2:
        check(brackets == [(1, -table.slit)], 'unexpected slit brackets or sheet parity')
    return distance(state, sheet, targets[-1]), early, defect, abs(length - table.length()), incidence


def verify(period, grid, subdivisions, rule):
    table = Table(period, subdivisions)
    bound, lowest, highest, column_drop, residual = table.check_geometry()
    center, width = PI / 7, PI
    if period == 2:
        center, width = PI / 4, ONE / 128
    elif period % 2:
        center, width = ZERO, table.beta
    results, abel = [], ZERO
    for radial in range(1, grid + 1):
        amplitude = table.beta * (1 + Decimal(radial) / (grid + 1)) / 4
        abel = max(abel, table.abel_defect(amplitude ** 2))
        for angular in range(1, grid + 1):
            phase = center + width * (2 * Decimal(angular) / (grid + 1) - 1)
            results.append(shoot(table, amplitude, phase, rule))
    closures, early, invariants, lengths, normals = zip(*results)
    print(f'q={period} k={table.scale} U={table.limit} n={table.power} shots={len(results)} '
          f'pinch_bound~{float(bound):.7g} majorizing_region_K=[{lowest:.8f},{highest:.8f}] '
          f'column_drop={column_drop:.2E} diff_K={residual:.2E}')
    print(f'  Abel={abel:.3E} return={max(closures):.3E} earlier_min={min(early):.3E} '
          f'drift={max(invariants):.3E} length={max(lengths):.3E} min_incidence={min(normals):.12f}', flush=True)
    check(abel < Decimal('1e-27'), 'independent quadratures disagree')
    check(max(max(closures), max(lengths), max(invariants)) < Decimal('1e-14'), 'shooting tolerance exceeded')
    check(min(early) > Decimal('1e-9') and min(normals) > Decimal('0.99'), 'early return or grazing')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--q', type=int, nargs='+', default=[2, 3, 4, 5, 6, 16])
    parser.add_argument('--grid', type=int, default=3, help='samples along each of the two open coordinates')
    parser.add_argument('--subdivisions', type=int, default=3,
                        help='shooting panels per dyadic interval of u; does not refine Abel quadratures')
    args = parser.parse_args()
    if min(args.q) < 2 or args.grid < 2 or args.subdivisions < 1:
        parser.error('q and grid must be >= 2, subdivisions >= 1')
    rule = tuple(extrapolation(10))
    for period in args.q:
        verify(period, args.grid, args.subdivisions, rule)
    control = Table(4, args.subdivisions, Decimal('1.01'))
    gap = shoot(control, control.beta / 3, PI / 5, rule)[0]
    check(gap > Decimal('1e-5'), 'detuned control falsely closed')
    print(f'PASS. Detuned q=4 (X stretched 1%): return gap={gap:.3E}. Numerical samples are not a proof.')


if __name__ == '__main__':
    main()
