// Row-major complex systems, one independently pivoted frequency per block.
__device__ double2 mul(double2 x, double2 y) {
    return make_double2(x.x * y.x - x.y * y.y, x.x * y.y + x.y * y.x);
}

__device__ double2 submul(double2 z, double2 x, double2 y) {
    return make_double2(z.x - x.x * y.x + x.y * y.y, z.y - x.x * y.y - x.y * y.x);
}

// Reuse each real projected circuit stamp across all frequencies on the device.
extern "C" __global__ void assemble(double2 *a, const double2 *coefficients,
                                    const double *stamps, const double *drive,
                                    int groups, int n, int k, int count) {
    int t = blockIdx.x * blockDim.x + threadIdx.x;
    if (t < count * n * k)
        a[count*n*n + t] = make_double2(drive[t % (n*k)], 0);
    if (t >= count * n * n) return;
    int f = t / (n*n);
    coefficients += f * groups;
    stamps += t % (n*n);
    double2 sum = make_double2(0, 0);
    #pragma unroll 4
    for (int g = 0; g < groups; ++g) {
        double weight = stamps[g*n*n];
        double2 c = coefficients[g];
        sum.x += weight * c.x;
        sum.y += weight * c.y;
    }
    a[t] = sum;
}

extern "C" __global__ void solve(double2 *a, double2 *b, int n, int k) {
    a += blockIdx.x * n * n;
    b += blockIdx.x * n * k;
    const int t = threadIdx.x;
    const int lane = t % 32, warp = t / 32, warps = blockDim.x / 32;
    __shared__ double2 col[512], top[512], rhs[512], inv;
    __shared__ int pivot;
    double smallest = 0, largest = 0;

    for (int p = 0; p < n; ++p) {
        if (!warp) {
            double best = 0;
            int index = p;
            for (int r = p + lane; r < n; r += 32) {
                double2 v = col[r] = a[r*n + p];
                double score = fabs(v.x) + fabs(v.y);
                if (score > best) {
                    best = score;
                    index = r;
                }
            }
            for (int step = 16; step; step /= 2) {
                double other = __shfl_down_sync(0xffffffff, best, step);
                int row = __shfl_down_sync(0xffffffff, index, step);
                if (other > best) {
                    best = other;
                    index = row;
                }
            }
            __syncwarp();
            if (!lane) {
                // A consistent RHS alone cannot detect numerical rank loss.
                smallest = p ? fmin(smallest, best) : best;
                largest = fmax(largest, best);
                pivot = smallest > (n * 2.220446049250313e-16) * largest ? index : -1;
                if (pivot >= 0) {
                    // Scale before squaring to keep the reciprocal in range.
                    double2 v = col[index];
                    double x = v.x / best, y = v.y / best;
                    double s = (1.0 / best) / (x*x + y*y);
                    inv = make_double2(x*s, -y*s);
                    col[index] = col[p];
                }
            }
        }
        __syncthreads();
        if (pivot < 0) {
            if (!t) b[0].x = __longlong_as_double(0x7ff8000000000000LL);
            return;
        }
        // Swap and normalize only the trailing columns and right-hand sides.
        for (int c = p + 1 + t; c < n; c += blockDim.x) {
            double2 z = top[c] = mul(a[pivot*n+c], inv);
            if (pivot != p) a[pivot*n+c] = a[p*n+c];
            a[p*n+c] = z;
        }
        for (int j = t; j < k; j += blockDim.x) {
            double2 z = rhs[j] = mul(b[pivot*k+j], inv);
            if (pivot != p) b[pivot*k+j] = b[p*k+j];
            b[p*k+j] = z;
        }
        __syncthreads();
        for (int r = p + 1 + warp; r < n; r += warps) {
            double2 m = col[r];
            for (int c = p + 1 + lane; c < n; c += 32)
                a[r*n+c] = submul(a[r*n+c], m, top[c]);
            for (int j = lane; j < k; j += 32)
                b[r*k+j] = submul(b[r*k+j], m, rhs[j]);
        }
        __syncthreads();
    }

    // Unit upper triangle. Narrow RHS blocks need more rows per warp.
    const int width = k > 16 ? 32 : k > 8 ? 16 : k > 4 ? 8 : k > 2 ? 4 : k;
    for (int p = n - 1; p > 0; --p) {
        for (int r = t / width; r < p; r += blockDim.x / width)
            for (int j = t % width; j < k; j += width)
                b[r*k+j] = submul(b[r*k+j], a[r*n+p], b[p*k+j]);
        __syncthreads();
    }
}

// Check each entry of AX against the unmodified B, including zero right-hand sides.
extern "C" __global__ void verify(const double2 *a, const double2 *b,
                                  const double2 *x, int n, int k, int count,
                                  int *failed) {
    int t = blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= count * n * k) return;
    int row = t / k, j = t % k;
    a += row * n;
    x += (row / n) * n * k + j;
    double2 error = b[t];
    // Scale by this row and full solution column so that near-zero nodes
    // in a grounded network do not turn valid roundoff into a failed solve.
    double row_norm = 0, x_norm = 0;
    #pragma unroll 4
    for (int i = 0; i < n; ++i) {
        double2 m = a[i], y = x[i*k];
        error = submul(error, m, y);
        row_norm += fabs(m.x) + fabs(m.y);
        x_norm = fmax(x_norm, fabs(y.x) + fabs(y.y));
    }
    double scale = row_norm * x_norm + fabs(b[t].x) + fabs(b[t].y);
    if (!(isfinite(scale) && fabs(error.x) + fabs(error.y) <= 1e-10 * scale))
        atomicExch(failed, 1);
}
