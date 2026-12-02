"""
    Units

Unit conversion factors used across the package. The generator writes lengths in mm, flows in
mm³/s and pressure drops in kg/(mm·s²); the package works in mm, L/min and mmHg.
"""
module Units

    export MM3_PER_L,
        S_PER_MIN,
        PA_PER_MMHG

    const MM3_PER_L = 1e6       # 1 L = 10⁶ mm³
    const S_PER_MIN = 60        # 1 min = 60 s
    const PA_PER_MMHG = 133.322 # 1 mmHg = 133.322 Pa

end
