# -----------------------------
# 全程使用 clang++ 
# -----------------------------

# 1. 编译器用系统 clang++
CXX = clang++

# 2. 编译选项
#   -std=c++17: 使用 C++17
#   -Wall -Wextra: 警告
#   -O3: 优化
#   -Xpreprocessor -fopenmp: 开启 OpenMP
CXXFLAGS = -std=c++17 -Wall -Wextra -O3 -Xpreprocessor -fopenmp

# 3. 链接选项
#   -L/opt/homebrew/opt/libomp/lib: libomp.dylib 路径
#   -lomp: 链接 libomp
LDFLAGS = -L/opt/homebrew/opt/libomp/lib -lomp

# 4. 如果你需要 Eigen 或其他头文件路径
INCLUDES = -I. -I/opt/homebrew/include/eigen3 -I/opt/homebrew/opt/libomp/include

# 5. 源文件列表
SRCS = main.C CKnew.C Conversions.C AFSolver7.C Test.C WENOT9.C Flux.C Alpha4.0.C ExactSolution.C ERS.C
OBJS = $(SRCS:.C=.o)

# 6. 目标名
TARGET = solver

# 默认目标
all: $(TARGET)

# 链接
$(TARGET): $(OBJS)
	$(CXX) $(CXXFLAGS) $(OBJS) -o $(TARGET) $(LDFLAGS)

# 编译
%.o: %.C
	$(CXX) $(CXXFLAGS) $(INCLUDES) -c $< -o $@

# 清理
clean:
	rm -f $(OBJS) $(TARGET)

# 运行
run: $(TARGET)
	./$(TARGET)
