# Use the same pinned measurement function as the association check and earlier timing study -
include("followup_panel.jl")

# Suppress preview messages outside the measured routine -
with_logger(NullLogger()) do

    # Measure the six first-fold cases from the current intact manifest -
    serial_times(only(ARGS))
end
