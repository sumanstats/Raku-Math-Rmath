/* C translation of base/R/TAOCP.R, preserving its 1-based indexing. */
static void RNG_Init_R_KT(Int32 seed) {
    Int32 x[200] = {0};
    Int32 ss = seed % 1073741821, s = ss - ss % 2 + 2;
    for (int j = 1; j <= 100; j++) {
        x[j] = s; s += s; if (s >= 1073741824) s = s - 1073741824 + 2;
    }
    x[2]++;
    for (int t = 69; t > 0;) {
        for (int j = 100; j >= 2; j--) x[2*j-1] = x[j];
        for (int j = 199; j >= 64; j -= 2) x[201-j] = x[j] - x[j] % 2;
        for (int j = 199; j >= 101; j--) if (x[j] % 2) {
            x[j-63] = (x[j-63] - x[j]) & 1073741823;
            x[j-100] = (x[j-100] - x[j]) & 1073741823;
        }
        if (ss % 2) {
            for (int j = 100; j >= 1; j--) x[j+1] = x[j];
            x[1] = x[101];
            if (x[101] % 2) x[38] = (x[38] - x[101]) & 1073741823;
        }
        if (ss) ss /= 2; else t--;
    }
    for (int j = 0; j < 63; j++) dummy[j] = x[j+38];
    for (int j = 0; j < 37; j++) dummy[j+63] = x[j+1];
    KT_pos = 100;
}
