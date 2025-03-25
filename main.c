#include "raylib.h"
#include "rlgl.h"
#include "raymath.h"
#include "math.h"
#include "string.h"
#include <stdlib.h>
#include <time.h>
#include<unistd.h>
#include <stdio.h>

//------------------------------------------------------------------------------------
// Program main entry point
//------------------------------------------------------------------------------------
//

#define max(a,b) \
    ({ __typeof__ (a) _a = (a); \
     __typeof__ (b) _b = (b); \
     _a > _b ? _a : _b; })

#define min(a,b) \
    ({ __typeof__ (a) _a = (a); \
     __typeof__ (b) _b = (b); \
     _a < _b ? _a : _b; })



// trail
// -------------------------------------------------------------------------
#define MAX_TRAIL_POINTS 100 // Maximum number of points in the trail
struct trail {
    Vector2 position[MAX_TRAIL_POINTS];
    int count;
    float hue;
};

void UpdateTrail(struct trail *trail, Vector2 newPoint) {
    if (trail->count < MAX_TRAIL_POINTS) {
        trail->position[trail->count++] = newPoint;
    } else {
        for (int i = 0; i < MAX_TRAIL_POINTS - 1; i++) {
            trail->position[i] = trail->position[i + 1];
        }
        trail->position[MAX_TRAIL_POINTS - 1] = newPoint;
    }
}

// Function to generate color from hue (ensuring proper RGB conversion)
Color ColorFromHue(float hue) {
    int h = (int)(hue * 360.0f) % 360;
    float s = 1.0f, v = 1.0f; // Saturation and Value are set to 1 for vibrant colors
    float c = v * s;
    float x = c * (1 - fabsf(fmodf(h / 60.0f, 2.0f) - 1));
    float m = v - c;
    float r, g, b;

    if (h < 60)      { r = c; g = x; b = 0; }
    else if (h < 120) { r = x; g = c; b = 0; }
    else if (h < 180) { r = 0; g = c; b = x; }
    else if (h < 240) { r = 0; g = x; b = c; }
    else if (h < 300) { r = x; g = 0; b = c; }
    else             { r = c; g = 0; b = x; }

    return (Color) {
        (unsigned char)((r + m) * 255),
        (unsigned char)((g + m) * 255),
        (unsigned char)((b + m) * 255),
        255 // Fully opaque
    };
}

void trail_draw(struct trail * trail)
{
    trail->hue += 0.001f;
    if (trail->hue > 1.0f) trail->hue -= 1.0f;

    // Draw the trail
    for (int i = 0; i < trail->count - 1; i++) {
        float alpha = (float)(i + 1) / trail->count; // Gradual fade effect
        // float segmentHue = fmodf(trail->hue + (float)i / trail->count, 1.0f); // Vary hue along trail
        float hue = trail->hue;
        Color trailColor = Fade(ColorFromHue(hue), alpha * 0.2);
        DrawLineV(trail->position[i], trail->position[i + 1], trailColor);
        // DrawLineEx(trail->position[i], trail->position[i + 1], i * 0.1, trailColor);
    }
}

// pendulum
// -------------------------------------------------------------------------
#define G 9.8  // gravitational constant
#define TIME_STEP 0.1
struct pendulum {
    double m1, m2;        // masses
    double l1, l2;        // lengths
    double theta1, omega1; // angle and angular velocity for pendulum 1
    double theta2, omega2; // angle and angular velocity for pendulum 2
};

// Derivatives for the double pendulum
void compute_derivatives(const struct pendulum *pendulum, struct pendulum *deriv) {
    double m1 = pendulum->m1, m2 = pendulum->m2;
    double l1 = pendulum->l1, l2 = pendulum->l2;
    double theta1 = pendulum->theta1, omega1 = pendulum->omega1;
    double theta2 = pendulum->theta2, omega2 = pendulum->omega2;

    double delta = theta2 - theta1;
    double denom1 = (m1 + m2) * l1 - m2 * l1 * cos(delta) * cos(delta);
    double denom2 = (l2 / l1) * denom1;

    deriv->theta1 = omega1;
    deriv->theta2 = omega2;
    deriv->omega1 = (m2 * l1 * omega1 * omega1 * sin(delta) * cos(delta) +
                    m2 * G * sin(theta2) * cos(delta) +
                    m2 * l2 * omega2 * omega2 * sin(delta) -
                    (m1 + m2) * G * sin(theta1)) / denom1;
    deriv->omega2 = (-m2 * l2 * omega2 * omega2 * sin(delta) * cos(delta) +
                    (m1 + m2) * G * sin(theta1) * cos(delta) -
                    (m1 + m2) * l1 * omega1 * omega1 * sin(delta) -
                    (m1 + m2) * G * sin(theta2)) / denom2;
}

// Runge-Kutta integration
void integrate(struct pendulum *pendulum) {
    struct pendulum deriv1, deriv2, deriv3, deriv4;
    struct pendulum temp;
    double step = TIME_STEP;

    compute_derivatives(pendulum, &deriv1);

    temp = *pendulum;
    temp.theta1 += 0.5 * step * deriv1.theta1;
    temp.theta2 += 0.5 * step * deriv1.theta2;
    temp.omega1 += 0.5 * step * deriv1.omega1;
    temp.omega2 += 0.5 * step * deriv1.omega2;
    compute_derivatives(&temp, &deriv2);

    temp = *pendulum;
    temp.theta1 += 0.5 * step * deriv2.theta1;
    temp.theta2 += 0.5 * step * deriv2.theta2;
    temp.omega1 += 0.5 * step * deriv2.omega1;
    temp.omega2 += 0.5 * step * deriv2.omega2;
    compute_derivatives(&temp, &deriv3);

    temp = *pendulum;
    temp.theta1 += step * deriv3.theta1;
    temp.theta2 += step * deriv3.theta2;
    temp.omega1 += step * deriv3.omega1;
    temp.omega2 += step * deriv3.omega2;
    compute_derivatives(&temp, &deriv4);

    pendulum->theta1 += step * (deriv1.theta1 + 2 * deriv2.theta1 + 2 * deriv3.theta1 + deriv4.theta1) / 6;
    pendulum->theta2 += step * (deriv1.theta2 + 2 * deriv2.theta2 + 2 * deriv3.theta2 + deriv4.theta2) / 6;
    pendulum->omega1 += step * (deriv1.omega1 + 2 * deriv2.omega1 + 2 * deriv3.omega1 + deriv4.omega1) / 6;
    pendulum->omega2 += step * (deriv1.omega2 + 2 * deriv2.omega2 + 2 * deriv3.omega2 + deriv4.omega2) / 6;
}



void pendulum_draw(struct pendulum *p)
{
    int screenWidth = GetScreenWidth();
    int screenHeight = GetScreenHeight();
    Vector2 center = {(int)(screenWidth / 2), (int)(screenHeight / 2)};

    // draw center circle
    DrawCircleV(center, 5, MAROON);

    // calculate mid point
    int x1 = (int)(p->l1 * sin(p->theta1)) + center.x;
    int y1 = (int)(p->l1 * cos(p->theta1)) + center.y;
    Vector2 first = {x1, y1};
    DrawLineV(center, first, WHITE);
    DrawCircleV(first, 5, MAROON);

    int x2 = (int)(p->l2 * sin(p->theta2)) + first.x;
    int y2 = (int)(p->l2 * cos(p->theta2)) + first.y;
    Vector2 second = {x2, y2};
    DrawLineV(first, second, WHITE);
    DrawCircleV(second, 5, MAROON);
}


// Grahpics
//-------------------------------------------------------

#define NUMBER_OF_ENTITIES 2000
#define PENDULUM_MASS_1 10
#define PENDULUM_MASS_2 10
#define PENDULUM_LEN_FACTOR 1
#define PENDULUM_DIFFERENCE 0.0001
// #define PENDULUM_DIFFERENT_LENGTH

struct entity {
    struct pendulum p;
    struct trail t;
};


struct entity entities[NUMBER_OF_ENTITIES];

void setup_pendulums(int pendulum_size, int start_angle_1, int start_angle_2)
{
    int pendulum_size_1 = (int)(pendulum_size * PENDULUM_LEN_FACTOR);
    int pendulum_size_2 = (int)(pendulum_size / PENDULUM_LEN_FACTOR);

    for (int i = 0; i < NUMBER_OF_ENTITIES; i++)
    {
        #ifdef PENDULUM_DIFFERENT_LENGTH
        pendulum_size_1 = pendulum_size_1 * 0.99;
        pendulum_size_2 = pendulum_size_2 * 0.99;
        #endif

        entities[i].p = (struct pendulum){
            PENDULUM_MASS_1, PENDULUM_MASS_2, // masses
            pendulum_size_1, pendulum_size_2,
            ((start_angle_1 - i * PENDULUM_DIFFERENCE) * 2 * PI / 360), 0,
            ((start_angle_2 - i * PENDULUM_DIFFERENCE) * 2 * PI / 360), 0,
        };

        // entities[i].t.hue = ((float)i - (NUMBER_OF_ENTITIES / 2)) / NUMBER_OF_ENTITIES;
        entities[i].t.hue = 0;
    }

}

void draw_pendulums(int screenWidth, int screenHeight)
{
    for(int i = 0; i < NUMBER_OF_ENTITIES; i++)
    {
        struct pendulum *p = &entities[i].p;
        struct trail *t = &entities[i].t;

        Vector2 center = {(int)(screenWidth / 2), (int)(screenHeight / 2)};
        int x1 = (int)(p->l1 * sin(p->theta1)) + center.x;
        int y1 = (int)(p->l1 * cos(p->theta1)) + center.y;
        Vector2 first = {x1, y1};
        int x2 = (int)(p->l2 * sin(p->theta2)) + first.x;
        int y2 = (int)(p->l2 * cos(p->theta2)) + first.y;
        Vector2 second = {x2, y2};
        UpdateTrail(t, second);

        // pendulum_draw(p);
        trail_draw(t);
        integrate(p);
    }

}


#define FULL_SCREEN


int main ()
{

#ifdef FULL_SCREEN
    int display = GetCurrentMonitor();
    // int screenWidth = 1600;
    // int screenHeight = 900;
    int screenWidth = GetMonitorWidth(display);
    int screenHeight = GetMonitorHeight(display);
    SetTraceLogLevel(LOG_ERROR);
#else
    int screenWidth = 1600;
    int screenHeight = 900;
#endif


    // SetConfigFlags(FLAG_MSAA_4X_HINT); 
    InitWindow(screenWidth, screenHeight, "pendulum test");
    HideCursor();

#ifdef FULL_SCREEN
    screenWidth = GetMonitorWidth(display);
    screenHeight = GetMonitorHeight(display);
#else
    screenWidth = GetScreenWidth();
    screenHeight = GetScreenHeight();
#endif

    const int pendulum_size = (int)(min(screenHeight, screenWidth) / 4.5);

    srand(time(NULL));
    int rand_angle_1 = rand() % 20 + 170;
    int rand_angle_2 = rand() % 20 + 170;
    setup_pendulums(pendulum_size, rand_angle_1, rand_angle_2);

    SetTargetFPS(60);

#ifdef FULL_SCREEN
    ToggleFullscreen();
    // ToggleBorderlessWindowed();
#endif


    time_t raw_timestamp;
    struct tm current_time;

    const char * font_file = "./assets/font.ttf";
    // const char * font_file = "./assets/Instruction.otf";

    // // Font f = LoadFont("./assets/font.ttf");
    // // Loading file to memory
    // int fileSize = 0;
    // unsigned char *fileData = LoadFileData(font_file, &fileSize);
    //
    // // Default font generation from TTF font
    // Font f = { 0 };
    // f.baseSize = 16;
    // f.glyphCount = 95;
    //
    // // Loading font data from memory data
    // // Parameters > font size: 16, no glyphs array provided (0), glyphs count: 95 (autogenerate chars array)
    // f.glyphs = LoadFontData(fileData, fileSize, 16, 0, 95, FONT_DEFAULT);


    Font f = LoadFontEx(font_file, 80, 0, 250);

    if(!IsFontValid(f)){
        printf("Invallid font!\n");
        return -1;
    }
    

    while (!WindowShouldClose())
    {

        if(time(&raw_timestamp) < 0) {
            break;
        }

        current_time = *localtime(&raw_timestamp);

        // Draw
        //----------------------------------------------------------------------------------
        BeginDrawing();
            ClearBackground(BLACK);

            draw_pendulums(screenWidth, screenHeight);

            DrawTextEx(f, TextFormat("%02i:%02i:%02i", current_time.tm_hour, current_time.tm_min, current_time.tm_sec), 
                (Vector2){screenWidth - 400, screenHeight - 100}, 80, 1, Fade(WHITE, 1));

            // DrawText(TextFormat("%02i : %02i : %02i", current_time.tm_hour, current_time.tm_min, current_time.tm_sec), 
            //     screenWidth - 450, screenHeight - 100, 80, Fade(WHITE, 1));

        EndDrawing();
    }

    CloseWindow();
    return 0;
}
