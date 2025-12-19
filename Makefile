.PHONY: all run test clean

BIN := hk
SRC := main.zig

$(BIN): $(SRC)
	zig build-exe $(SRC) \
		-O ReleaseFast \
		-mcpu=native \
		-femit-bin=$(BIN)

all: $(BIN)

run: $(BIN)
	./$(BIN) < test.1.txt
	# ./$(BIN) < test.2.txt
	hyperfine --runs 10 './$(BIN) < test.1.txt' 2>/dev/null
	# hyperfine --runs 10 './$(BIN) < test.2.txt' 2>/dev/null

test:
	zig test $(SRC)

clean:
	rm -f $(BIN) $(BIN).o

