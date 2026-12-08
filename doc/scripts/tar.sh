# 打包源码供远端编译。必须排除本地构建产物：
#  - Make/linux* 对象目录（.dep 内含本地绝对路径，会污染远端 make）
#  - lnInclude 符号链接森林（远端 wmake 自行重建）
tar -zcvf ./package/src.tar.gz \
    --exclude='src/*/Make/linux*' \
    --exclude='src/*/*/Make/linux*' \
    --exclude='src/*/*/*/Make/linux*' \
    --exclude='src/*/*/*/*/Make/linux*' \
    --exclude='src/*/*/*/*/*/Make/linux*' \
    --exclude='src/*/*/*/*/*/*/Make/linux*' \
    --exclude='src/*/applications' \
    --exclude='lnInclude' \
    src
tar -zcvf ./package/applications.tar.gz \
    --exclude='*/Make/linux*' \
    --exclude='lnInclude' \
    applications/