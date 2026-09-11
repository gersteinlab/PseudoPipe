class fastaSeqFile:
    """Iterator that reads FASTA files and returns sequences as lists of lines"""
    
    def __init__(self, fileName):
        try:
            self.file = open(fileName, 'r')
        except IOError as e:
            print(f'Cannot open "{fileName}": {e}', file=sys.stderr)
            raise
        self.fileName = fileName
        self.iterMode = False  # Changed to boolean for clarity

        # Skip leading non-header lines
        self.fileIt = iter(self.file)
        self.defLine = ''
        for l in self.fileIt:
            if l.startswith('>'):
                self.defLine = l
                break

    def __iter__(self):
        """Returns a new iterator for the file"""
        if self.iterMode:
            # Return a copy for new iteration
            new_iter = fastaSeqFile(self.fileName)
            new_iter.iterMode = True
            return new_iter
        self.iterMode = True
        return self

    def __next__(self):
        """Returns next sequence as [header_line, seq_line1, seq_line2, ...]"""
        if not self.defLine:
            self.file.close()
            raise StopIteration
            
        sequence = [self.defLine]
        self.defLine = ''
        
        for line in self.fileIt:
            if line.startswith('>'):
                self.defLine = line
                break
            sequence.append(line)
            
        if not sequence[1:]:  # No sequence lines after header
            raise ValueError(f"Empty sequence after header: {sequence[0]}")
            
        return sequence

    def __del__(self):
        """Ensure file handle is closed when object is garbage collected"""
        if hasattr(self, 'file') and not self.file.closed:
            self.file.close()
