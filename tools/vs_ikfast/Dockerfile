# OpenRAVE 0.9 with sympy 0.7.1, the version IKFast is known to work with, as
# MoveIt's IKFast script pins it; the image's own sympy (0.7.4) fails on some
# arms, a planar one of three joints among them.
#
#   docker build -t varietas/ikfast tools/vs_ikfast
#   IMAGE=varietas/ikfast tools/vs_ikfast/generate_typed.sh
FROM personalrobotics/ros-openrave
ADD --checksum=sha256:b4ad418d4301a8a26999f91eb816a0136ffae92007f6deb14eb329b6fbd7350b \
    https://files.pythonhosted.org/packages/0f/bc/104757e5baf262211bb42c10c404cb4912d206ddf596dd752ae0ae9e09ff/sympy-0.7.1.tar.gz \
    /tmp/sympy.tar.gz
RUN cd /tmp && tar xzf sympy.tar.gz && cd sympy-0.7.1 && python setup.py -q install && cd / && rm -rf /tmp/sympy*
