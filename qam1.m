function QAM = qam1(st, M)
    st_reshape = reshape(st.', log2(M), []).';
    st_dec = bi2de(st_reshape, 'left-msb');
    QAM = qammod(st_dec, M) .* exp(-1j*pi/log2(M));
end