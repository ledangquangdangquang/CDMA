function st_rx = qamde1(QAM, M)
    DEMOD = qamdemod(QAM  .* exp(1j*pi/log2(M)), M);
    st_bin = de2bi(DEMOD, 'left-msb');
    st_rx = reshape(st_bin.', [], 1).';
end