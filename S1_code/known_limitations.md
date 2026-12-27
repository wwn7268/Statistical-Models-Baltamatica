# Known engineering limitations

The representative tests establish compile/load usability and selected numerical behavior in the stated Windows x64 environment. They do not constitute complete release qualification.

Not comprehensively covered in the retained test set:

- every empty, malformed, NaN/Inf or extreme-size input combination;
- forced allocation-failure paths;
- long-duration repeated load/unload behavior;
- AddressSanitizer or an equivalent memory-safety run;
- Linux or another SDK major version;
- multi-threading, GPU execution, ABI drift and all downstream deployment configurations.

Algorithm-specific limitations and complexity are listed in the [S6 function manifest](../S6_documentation/function_manifest.tsv). Binaries should be rebuilt and retested for a changed compiler, SDK, operating system or architecture.
