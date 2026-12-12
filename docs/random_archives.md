# Random-engine archives

A saved random-number generator resumes its stream only with the same C++
standard library, libc++ or libstdc++. Loading an archive written with the
other library raises an error and leaves the generator unchanged. Results are
not guaranteed identical across platforms. Old archives that hold only a seed
restart from that seed.
