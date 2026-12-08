.PHONY: build test vet fmt examples clean

build:
	go build -o bin/motifscan ./cmd/motifscan

test:
	go test ./...

vet:
	go vet ./...

fmt:
	gofmt -l .

examples:
	bash examples/run_examples.sh

clean:
	rm -rf bin
