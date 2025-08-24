#include <SDL3/SDL.h>
#include <iostream>
#include <vector>
#include <algorithm>
#include <chrono>

#define N 50
#define sizeM ((N+2)*(N+2))
#define IX(i,j) ((i) + (N+2)*(j))
#define h (1.0f / N)

void add_mouse_input(float* dens, float* u, float* v,
    int mouseX, int mouseY,
    int prevMouseX, int prevMouseY,
    int windowWidth, int windowHeight)
{
    if (prevMouseX < 0 || prevMouseY < 0) return;

    int i = (mouseY * N) / windowHeight + 1;
    int j = (mouseX * N) / windowWidth + 1;

    if (i < 1) i = 1; if (i > N) i = N;
    if (j < 1) j = 1; if (j > N) j = N;

    dens[IX(i, j)] += 100.0f;

    float vx = (mouseX - prevMouseX) * 0.7f;
    float vy = (mouseY - prevMouseY) * 0.7f;

    int radius = 1;
    for (int di = -radius; di <= radius; di++) {
        for (int dj = -radius; dj <= radius; dj++) {
            int ni = i + di;
            int nj = j + dj;
            if (ni < 1 || ni > N || nj < 1 || nj > N) continue;
            u[IX(ni, nj)] += (mouseX - prevMouseX) * 0.7f; 
            v[IX(ni, nj)] += -(mouseY - prevMouseY) * 0.7f;  

        }
    }
}




void set_bnd(int b, float* x) {
    int i;
    for (i = 1; i <= N; i++) {
        x[IX(0, i)] = b == 1 ? -x[IX(1, i)] : x[IX(1, i)];
        x[IX(N + 1, i)] = b == 1 ? -x[IX(N, i)] : x[IX(N, i)];
        x[IX(i, 0)] = b == 2 ? -x[IX(i, 1)] : x[IX(i, 1)];
        x[IX(i, N + 1)] = b == 2 ? -x[IX(i, N)] : x[IX(i, N)];
    }
    x[IX(0, 0)] = 0.5f * (x[IX(1, 0)] + x[IX(0, 1)]);
    x[IX(0, N + 1)] = 0.5f * (x[IX(1, N + 1)] + x[IX(0, N)]);
    x[IX(N + 1, 0)] = 0.5f * (x[IX(N, 0)] + x[IX(N + 1, 1)]);
    x[IX(N + 1, N + 1)] = 0.5f * (x[IX(N, N + 1)] + x[IX(N + 1, N)]);
}

void add_source(float* x, float* s, float dt) {
    int size = (N + 2) * (N + 2);
    for (int i = 0; i < size; i++) x[i] += dt * s[i];
}

void diffuse(int b, float* x, float* x0, float diff, float dt) {
    float a = dt * diff * N * N;
    for (int k = 0; k < 20; k++) {
        for (int i = 1; i <= N; i++)
            for (int j = 1; j <= N; j++)
                x[IX(i, j)] = (x0[IX(i, j)] + a * (x[IX(i - 1, j)] + x[IX(i + 1, j)] + x[IX(i, j - 1)] + x[IX(i, j + 1)])) / (1 + 4 * a);
        set_bnd(b, x);
    }
}

void advect(int b, float* d, float* d0, float* u, float* v, float dt) {
    float dt0 = dt * N;
    for (int i = 1; i <= N; i++) {
        for (int j = 1; j <= N; j++) {
            float x = i - dt0 * u[IX(i, j)];
            float y = j - dt0 * v[IX(i, j)];
            if (x < 0.5f) x = 0.5f; if (x > N + 0.5f) x = N + 0.5f;
            if (y < 0.5f) y = 0.5f; if (y > N + 0.5f) y = N + 0.5f;
            int i0 = (int)x, i1 = i0 + 1;
            int j0 = (int)y, j1 = j0 + 1;
            float s1 = x - i0, s0 = 1 - s1;
            float t1 = y - j0, t0 = 1 - t1;
            d[IX(i, j)] = s0 * (t0 * d0[IX(i0, j0)] + t1 * d0[IX(i0, j1)]) + s1 * (t0 * d0[IX(i1, j0)] + t1 * d0[IX(i1, j1)]);
        }
    }
    set_bnd(b, d);
}

void project(float* u, float* v, float* p, float* div) {
    for (int i = 1; i <= N; i++)
        for (int j = 1; j <= N; j++) {
            div[IX(i, j)] = -0.5f * h * (u[IX(i + 1, j)] - u[IX(i - 1, j)] + v[IX(i, j + 1)] - v[IX(i, j - 1)]);
            p[IX(i, j)] = 0;
        }
    set_bnd(0, div); set_bnd(0, p);
    for (int k = 0; k < 20; k++)
        for (int i = 1; i <= N; i++)
            for (int j = 1; j <= N; j++)
                p[IX(i, j)] = (div[IX(i, j)] + p[IX(i - 1, j)] + p[IX(i + 1, j)] + p[IX(i, j - 1)] + p[IX(i, j + 1)]) / 4;
    set_bnd(0, p);
    for (int i = 1; i <= N; i++)
        for (int j = 1; j <= N; j++) {
            u[IX(i, j)] -= 0.5f * (p[IX(i + 1, j)] - p[IX(i - 1, j)]) / h;
            v[IX(i, j)] -= 0.5f * (p[IX(i, j + 1)] - p[IX(i, j - 1)]) / h;
        }
    set_bnd(1, u); set_bnd(2, v);
}

void vel_step(float* u, float* v, float* u0, float* v0, float visc, float dt) {
    add_source(u, u0, dt); add_source(v, v0, dt);
    std::swap(u0, u); diffuse(1, u, u0, visc, dt);
    std::swap(v0, v); diffuse(2, v, v0, visc, dt);
    project(u, v, u0, v0);
    std::swap(u0, u); std::swap(v0, v);
    advect(1, u, u0, u, v0, dt); advect(2, v, v0, u, v, dt);
    project(u, v, u0, v0);
}

void dens_step(float* x, float* x0, float* u, float* v, float diff, float dt) {
    add_source(x, x0, dt);
    std::swap(x0, x); diffuse(0, x, x0, diff, dt);
    std::swap(x0, x); advect(0, x, x0, u, v, dt);
}
//initial conditions here 
void get_from_UI(float* d, float* u, float* v) {
    // for (int i = 0; i < sizeM; i++) u[i] = v[i] = d[i] = 0;
     //d[IX(N / 2, N / 2)] = 100; // density source
     //u[IX(N / 2, N / 2)] = 50;  // velocity source
}

std::vector<std::vector<SDL_Color>> drawInMatrix(float* dens) {
    std::vector<std::vector<SDL_Color>> matrix(N, std::vector<SDL_Color>(N));
    for (int i = 1; i <= N; i++) {
        for (int j = 1; j <= N; j++) {
            float d = std::min(std::max(dens[IX(i, j)], 0.0f), 1.0f);

            float smokeR = std::min(d * 255.0f, 255.0f);
            float smokeG = std::min(d * 128.0f, 128.0f);
            float smokeB = std::min(d * 64.0f, 64.0f);

            float alpha = d;
const int bgR = 200, bgG = 200, bgB = 200;

Uint8 r = static_cast<Uint8>(smokeR * alpha + bgR * (1.0f - alpha));
Uint8 g = static_cast<Uint8>(smokeG * alpha + bgG * (1.0f - alpha));
Uint8 b = static_cast<Uint8>(smokeB * alpha + bgB * (1.0f - alpha));


            matrix[i - 1][j - 1] = { r, g, b, 255 };
        }
    }
    return matrix;
}






float prevMouseX = -1, prevMouseY = -1;
static float u[sizeM], v[sizeM], u_prev[sizeM], v_prev[sizeM];
static float dens[sizeM], dens_prev[sizeM];
int main(int argc, char* argv[]) {


    if (!SDL_Init(SDL_INIT_VIDEO)) {
        std::cerr << "SDL_Init failed: " << SDL_GetError() << std::endl;
        return 1;
    }
    SDL_Window* window = SDL_CreateWindow("Pixel Matrix", 800, 600, 0);
    if (!window) { std::cerr << SDL_GetError() << std::endl; SDL_Quit(); return 1; }
    SDL_Renderer* renderer = SDL_CreateRenderer(window, nullptr);
    if (!renderer) { SDL_DestroyWindow(window); SDL_Quit(); return 1; }

    bool running = true;
    SDL_Event e;

    auto lastTime = std::chrono::high_resolution_clock::now();

    while (running) {
        while (SDL_PollEvent(&e)) if (e.type == SDL_EVENT_QUIT) running = false;

        float mouseX, mouseY;
        Uint32 mouseState = SDL_GetMouseState(&mouseX, &mouseY);

        if (mouseState & SDL_BUTTON_MASK(SDL_BUTTON_LEFT)) {
            add_mouse_input(dens, u, v,
                static_cast<int>(mouseX),
                static_cast<int>(mouseY),
                static_cast<int>(prevMouseX),
                static_cast<int>(prevMouseY),
                800, 600);
        }

        prevMouseX = mouseX;
        prevMouseY = mouseY;

        auto now = std::chrono::high_resolution_clock::now();
        float dt = std::chrono::duration<float>(now - lastTime).count();
        lastTime = now;

        SDL_SetRenderDrawColor(renderer, 255, 255, 255, 255);
        SDL_RenderClear(renderer);

        get_from_UI(dens, u, v);
        vel_step(u, v, u_prev, v_prev, 0.0001f, dt);
        dens_step(dens, dens_prev, u, v, 0.001f, dt);

        float decayRate = 1.2f; 
        float decayFactor = std::exp(-decayRate * dt);
        for (int idx = 0; idx < sizeM; idx++) dens[idx] *= decayFactor;

        auto matrix = drawInMatrix(dens);

        int cellWidth = 800 / N;
        int cellHeight = 600 / N;
        for (int i = 0; i < N; i++)
            for (int j = 0; j < N; j++) {
                SDL_FRect rect = { j * cellWidth, i * cellHeight, float(cellWidth), float(cellHeight) };
                SDL_SetRenderDrawColor(renderer, matrix[i][j].r, matrix[i][j].g, matrix[i][j].b, 255);
                SDL_RenderFillRect(renderer, &rect);
            }

        SDL_RenderPresent(renderer);
        SDL_Delay(8); 
    }

    SDL_DestroyRenderer(renderer);
    SDL_DestroyWindow(window);
    SDL_Quit();
    return 0;
}
