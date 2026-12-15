# Tests of private procs: `include` makes them visible.
import std/unittest
include drc

proc line(x: float, p: array[2, float], grad: var array[2, float]): float {.nimcall.} =
  grad = [1.0, x]
  p[0] + p[1] * x

suite "IRLS":
  test "a stalled refit reports the residuals and scale of its parameters":
    # A straight line y ≈ x with one gross error. With gtol = 0 a refit never
    # counts as stationary, and with ftol = xtol = 0 nothing else stops it, so
    # the first refit moves the parameters and then stalls.
    let
      x = [0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0]
      y = [0.1, 0.9, 2.2, 2.9, 4.1, 30.0, 6.0, 7.1, 7.9, 9.2]
      w = [1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0]
      start = LMResult[2](params: [5.0, 0.0])
      opts = FitOptions(lm: LMOptions(ftol: 0.0, xtol: 0.0, gtol: 0.0))
    let r = irls(
      line,
      x,
      y,
      w,
      start,
      [true, true],
      [-Inf, -Inf],
      [Inf, Inf],
      Huber,
      1.345,
      1e-9,
      1e-10,
      opts,
    )
    check r.fit.status == lmStalled
    check not r.converged
    check r.fit.params != start.params
    var grad: array[2, float]
    var residuals: seq[float]
    for i in 0 ..< x.len:
      residuals.add y[i] - line(x[i], r.fit.params, grad)
      check abs(r.residuals[i] - residuals[i]) < 1e-12
    check abs(r.scale - madScale(residuals)) < 1e-12
