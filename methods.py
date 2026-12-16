import numpy as np

def midpoint_derivative(t, y):
    """
    Approximates the first derivative at interior points using
    the three-point midpoint formula. Returns a list containing
    two fewer elements than y.
    """
    check_h(t)
    m=[]
    h=t[1]-t[0]
    for i in range(1,len(y)-1):
        m.append((y[i+1]-y[i-1])/(2*h))
    return m
def derivative_with_endpoints(t, y):
    """
    Approximates the first derivative at all data points using
    the midpoint formula at interior points and the three-point
    endpoint formulas at the endpoints. Returns a list of the
    same length as y.
    """
    check_h(t)
    h = t[1] - t[0]
    m=[]
    m.append((-3*y[0] + 4*y[1] - y[2]) / (2*h))
    m.extend(midpoint_derivative(t, y))
    m.append((3*y[-1] - 4*y[-2] + y[-3]) / (2*h))
    return m
def composite_simpsons_rule(t, y):
    """
    Approximates the definite integral over the given time
    interval using Composite Simpson's Rule. Requires equally
    spaced data and an even number of subintervals.
    Returns the integral approximation.
    """
    check_h(t)
    if len(t)%2:
        h = t[1] - t[0]
        o=sum(y[i] for i in range(1, len(y)-1, 2))
        e=sum(y[i] for i in range(2, len(y)-1, 2))

        s= (h/3) * (y[0] + 4*o + 2*e + y[-1])
        return s
    raise RuntimeError("Odd number of intervals n")

def third_derivative(t, y):
    """
    Approximates the third derivative using a five-point
    centered finite-difference formula. Excludes the first
    two and last two data points. Returns a list containing
    four fewer elements than y.
    """
    check_h(t)
    h = t[1] - t[0]
    m = []
    for i in range(2, len(y)-2):
        value = (
            y[i+2]
            - 2*y[i+1]
            + 2*y[i-1]
            - y[i-2]
        ) / (2*h**3)
        m.append(value)
    return m

def slice_array(t, y, h):
    """
    Subsamples the time and data arrays by retaining every
    kth data point to obtain the desired step size h.
    Returns the subsampled time and data arrays.
    """
    check_h(t)
    k = round(h / (t[1] - t[0]))
    return t[::k], y[::k]

def check_h(t):
    """
    Throws error if step size h is not constant.
    """
    for i in range(1,len(t)-1):
        if t[i] - t[i - 1] != t[i + 1] - t[i]:
            raise RuntimeError("Step size h not constant")
    return

