
#include <math.h>
#include <stdbool.h>

#define DEG2RAD 0.01745329252f
#define RAD2DEG 57.2957795f

#define KP_DEFAULT 0.5f
#define KI_DEFAULT 0.45f//0.4 - 0.45
/*
KP controla la velocidad de respuesta

KI controla el amortiguamiento y corrección de sesgo

Muy poco KI causa oscilaciones grandes y persistentes
*/
// Limite del integrador (anti-windup)
#define INTEGRATOR_LIMIT 0.1f

typedef struct {
    float q0, q1, q2, q3;
    float integralFBx, integralFBy, integralFBz;
    float twoKp;
    float twoKi;
} mahony_ahrs_t;

void Mahony_Init_ya(mahony_ahrs_t *f, float kp, float ki) {
    f->q0 = 1.0f;
    f->q1 = 0.0f;
    f->q2 = 0.0f;
    f->q3 = 0.0f;

    f->integralFBx = 0.0f;
    f->integralFBy = 0.0f;
    f->integralFBz = 0.0f;

    f->twoKp = 2.0f * kp;
    f->twoKi = 2.0f * ki;
}
void EulerToQuaternion(float roll, float pitch, float yaw, 
                      float *q0, float *q1, float *q2, float *q3) {
    float cr = cosf(roll * 0.5f);
    float sr = sinf(roll * 0.5f);
    float cp = cosf(pitch * 0.5f);
    float sp = sinf(pitch * 0.5f);
    float cy = cosf(yaw * 0.5f);
    float sy = sinf(yaw * 0.5f);
    
    *q0 = cr * cp * cy + sr * sp * sy;
    *q1 = sr * cp * cy - cr * sp * sy;
    *q2 = cr * sp * cy + sr * cp * sy;
    *q3 = cr * cp * sy - sr * sp * cy;
}
void CalibrateInitialOrientation(mahony_ahrs_t *f, float ax, float ay, float az,
                                float mx, float my, float mz) {
    // Normalizar acelerómetro (vector gravedad)
    float recipNorm = 1.0f / sqrtf(ax*ax + ay*ay + az*az);
    ax *= recipNorm;
    ay *= recipNorm; 
    az *= recipNorm;
    
    // Calcular roll y pitch a partir del acelerómetro
    float roll0 = atan2f(ay, az);
    float pitch0 = atan2f(-ax, sqrtf(ay*ay + az*az));
    
    // Si tenemos magnetómetro, calcular yaw
    if (!isnan(mx) && !isnan(my) && !isnan(mz)) {
        // Normalizar magnetómetro
        recipNorm = 1.0f / sqrtf(mx*mx + my*my + mz*mz);
        mx *= recipNorm;
        my *= recipNorm;
        mz *= recipNorm;
        
        // Compensar por tilt (roll y pitch)
        float cosRoll = cosf(roll0);
        float sinRoll = sinf(roll0);
        float cosPitch = cosf(pitch0);
        float sinPitch = sinf(pitch0);
        
        float mx_comp = mx * cosPitch + my * sinRoll * sinPitch + mz * cosRoll * sinPitch;
        float my_comp = my * cosRoll - mz * sinRoll;
        
        float yaw0 = -atan2f(my_comp, mx_comp);
        
        // Convertir ángulos Euler a cuaternión
        EulerToQuaternion(roll0, pitch0, yaw0, &f->q0, &f->q1, &f->q2, &f->q3);
    } else {
        // Solo con acelerómetro (yaw = 0)
        EulerToQuaternion(roll0, pitch0, 0.0f, &f->q0, &f->q1, &f->q2, &f->q3);
    }
}
void Mahony_InitWithCalibration(mahony_ahrs_t *f, float kp, float ki,
                               float ax, float ay, float az,  // acelerómetro en reposo
                               float mx, float my, float mz) { // magnetómetro en reposo
    // Inicializar estructura
    Mahony_Init_ya(f, kp, ki);
    
    // Calcular orientación inicial a partir de sensores
    CalibrateInitialOrientation(f, ax, ay, az, mx, my, mz);
}



void set_KP_KI(mahony_ahrs_t *f, float kp, float ki) {
    f->twoKp = 2.0f * kp;
    f->twoKi = 2.0f * ki;
}
// Añade estas definiciones si no existen
#ifndef MAX_GYRO_RAD_S
#define MAX_GYRO_RAD_S 2.0f// 20.0f   // máximo razonable de velocidad angular (rad/s). ~1145 deg/s = 20 rad/s
#endif

#ifndef ACC_SQ_INVALID_LOW
#define ACC_SQ_INVALID_LOW 0.0f//0.04f  // (0.2g)^2 — ajusta si necesario
#endif
#ifndef ACC_SQ_INVALID_HIGH
#define ACC_SQ_INVALID_HIGH 2.0f//9.0f   // (3g)^2 — ajusta si necesario
#endif

// Filtro exponencial simple (alpha cercano a 1 = más suavizado)
static float filt_alpha = 0.0f; // ajustar entre 0.5..0.98 (más alto = menos suavizado)
static float gyro_fx = 0.0f, gyro_fy = 0.0f, gyro_fz = 0.0f;
static float acc_fx  = 0.0f, acc_fy  = 0.0f, acc_fz  = 0.0f;
float clamp(float v, float m)
{
    if (v >  m) return  m;
    if (v < -m) return -m;
    return v;
}
//#define CLAMP(v, m) ((v) > (m) ? (m) : ((v) < -(m) ? -(m) : (v)))

void Mahony_UpdateIMU(mahony_ahrs_t *f,
                      float gx, float gy, float gz,   // entradas DEL SENSOR (asegúrate de saber si vienen en deg/s)
                      float ax, float ay, float az,
                      float dt)
{
    if (dt <= 0.0f) return;

    // --- 1) Seguridad básica de entradas ---
    if (!isfinite(gx) || !isfinite(gy) || !isfinite(gz) ||
        !isfinite(ax) || !isfinite(ay) || !isfinite(az)) {
        return;
    }

    // --- 2) Convertir gyro a rad/s si sospechas deg/s
    // Si tus giros ya vienen en rad/s, comenta las tres líneas siguientes.
    // (Si no estás seguro, prueba con estas líneas descomentadas.)
    const int SENSOR_GYRO_IN_DEG_PER_S = 1; // pon 1 si vienen en deg/s, 0 si ya están en rad/s
    if (SENSOR_GYRO_IN_DEG_PER_S) {
        gx *= DEG2RAD; gy *= DEG2RAD; gz *= DEG2RAD;
    }

    // --- 3) Filtrado exponencial simple para reducir picos ---
    // Nota: las variables filt_alpha y gyro_fx... son estáticas arriba.
    gyro_fx = filt_alpha * gyro_fx + (1.0f - filt_alpha) * gx;
    gyro_fy = filt_alpha * gyro_fy + (1.0f - filt_alpha) * gy;
    gyro_fz = filt_alpha * gyro_fz + (1.0f - filt_alpha) * gz;

    acc_fx = filt_alpha * acc_fx + (1.0f - filt_alpha) * ax;
    acc_fy = filt_alpha * acc_fy + (1.0f - filt_alpha) * ay;
    acc_fz = filt_alpha * acc_fz + (1.0f - filt_alpha) * az;

    // Usaremos versiones filtradas de ahora en adelante
    gx = gyro_fx; gy = gyro_fy; gz = gyro_fz;
    ax = acc_fx;  ay = acc_fy;  az = acc_fz;

    // --- 4) Limitar magnitud de giros (protección contra picos) ---

    gx = clamp(gx, MAX_GYRO_RAD_S);
    gy = clamp(gy, MAX_GYRO_RAD_S);
    gz = clamp(gz, MAX_GYRO_RAD_S);

    // --- 5) Comprueba magnitud del acelerómetro (comparaciones con valores al cuadrado) ---
    float accMagSq = ax*ax + ay*ay + az*az;
    int accel_valid = (accMagSq > ACC_SQ_INVALID_LOW && accMagSq < ACC_SQ_INVALID_HIGH);

    float recipNorm;
    float halfvx=0.0f, halfvy=0.0f, halfvz=0.0f;
    float halfex=0.0f, halfey=0.0f, halfez=0.0f;
    float qa,qb,qc;

    if (accel_valid) {
        recipNorm = 1.0f / sqrtf(accMagSq);
        ax *= recipNorm; ay *= recipNorm; az *= recipNorm;

        // estimación del vector gravedad a partir del cuaternión
        float vx = 2.0f*(f->q1*f->q3 - f->q0*f->q2);
        float vy = 2.0f*(f->q0*f->q1 + f->q2*f->q3);
        float vz = f->q0*f->q0 - f->q1*f->q1 - f->q2*f->q2 + f->q3*f->q3;

        halfvx = 0.5f * vx;
        halfvy = 0.5f * vy;
        halfvz = 0.5f * vz;

        halfex = (ay * halfvz - az * halfvy);
        halfey = (az * halfvx - ax * halfvz);
        halfez = (ax * halfvy - ay * halfvx);

        // integral solo si Ki > 0 y acelerómetro válido
        if (f->twoKi > 0.0f) {
            f->integralFBx += f->twoKi * halfex * dt;
            f->integralFBy += f->twoKi * halfey * dt;
            f->integralFBz += f->twoKi * halfez * dt;
            // anti-windup
            if (f->integralFBx >  INTEGRATOR_LIMIT) f->integralFBx =  INTEGRATOR_LIMIT;
            if (f->integralFBx < -INTEGRATOR_LIMIT) f->integralFBx = -INTEGRATOR_LIMIT;
            if (f->integralFBy >  INTEGRATOR_LIMIT) f->integralFBy =  INTEGRATOR_LIMIT;
            if (f->integralFBy < -INTEGRATOR_LIMIT) f->integralFBy = -INTEGRATOR_LIMIT;
            if (f->integralFBz >  INTEGRATOR_LIMIT) f->integralFBz =  INTEGRATOR_LIMIT;
            if (f->integralFBz < -INTEGRATOR_LIMIT) f->integralFBz = -INTEGRATOR_LIMIT;

            gx += f->integralFBx;
            gy += f->integralFBy;
            gz += f->integralFBz;
        }

        // corrección proporcional
        gx += f->twoKp * halfex;
        gy += f->twoKp * halfey;
        gz += f->twoKp * halfez;
    } else {
        // acelerómetro inválido => debilitar integrador (decay) para que no acumule basura
        f->integralFBx *= 0.95f;
        f->integralFBy *= 0.95f;
        f->integralFBz *= 0.95f;
        // No aplicar corrección proporcional basada en acc (dejamos sólo gyro)
    }

    // --- 6) Integración de cuaterniones (defensiva) ---
    gx *= (0.5f * dt);
    gy *= (0.5f * dt);
    gz *= (0.5f * dt);

    qa = f->q0; qb = f->q1; qc = f->q2;

    f->q0 += (-qb * gx - qc * gy - f->q3 * gz);
    f->q1 += ( qa * gx + qc * gz - f->q3 * gy);
    f->q2 += ( qa * gy - qb * gz + f->q3 * gx);
    f->q3 += ( qa * gz + qb * gy - qc * gx);

    // --- 7) normalizar con chequeo y reinit si hay NaN/Inf ---
    float norm = f->q0*f->q0 + f->q1*f->q1 + f->q2*f->q2 + f->q3*f->q3;
    if (!isfinite(norm) || norm < 1e-9f) {
        // recuperación: reinicializar con orientación basada en acelerómetro si válida
        if (accel_valid) {
            float roll0 = atan2f(ay, az);
            float pitch0 = atan2f(-ax, sqrtf(ay*ay + az*az));
            // yaw = 0 fallback
            EulerToQuaternion(roll0, pitch0, 0.0f, &f->q0, &f->q1, &f->q2, &f->q3);
        } else {
            // si no hay accel válido, reset suave a identidad
            f->q0 = 1.0f; f->q1 = f->q2 = f->q3 = 0.0f;
        }
        // limpiar integrador
        f->integralFBx = f->integralFBy = f->integralFBz = 0.0f;
        return;
    }
    recipNorm = 1.0f / sqrtf(norm);
    f->q0 *= recipNorm; f->q1 *= recipNorm; f->q2 *= recipNorm; f->q3 *= recipNorm;
}

void Mahony_GetEuler(mahony_ahrs_t *f, float *roll, float *pitch, float *yaw) {
    *roll  = atan2f(2.0f*(f->q0*f->q1 + f->q2*f->q3),
                    1.0f - 2.0f*(f->q1*f->q1 + f->q2*f->q2)) * RAD2DEG;

    float sinp = 2.0f*(f->q0*f->q2 - f->q3*f->q1);

    if (fabsf(sinp) >= 1.0f)
        *pitch = copysignf(90.0f, sinp);
    else
        *pitch = asinf(sinp) * RAD2DEG;

    *yaw = atan2f(2.0f*(f->q0*f->q3 + f->q1*f->q2),
                  1.0f - 2.0f*(f->q2*f->q2 + f->q3*f->q3)) * RAD2DEG;
}

void Mahony_Update(mahony_ahrs_t *f,
                   float gx, float gy, float gz,   // rad/s
                   float ax, float ay, float az,   // g (o proporcional)
                   float mx, float my, float mz,   // magnetómetro (idealmente calibrado)
                   float dt) {

    if (dt <= 0.0f) return;

    const float EEPS = 1e-9f;

    float recipNorm;
    float q0 = f->q0, q1 = f->q1, q2 = f->q2, q3 = f->q3;
    float halfvx = 0.0f, halfvy = 0.0f, halfvz = 0.0f;
    float halfex = 0.0f, halfey = 0.0f, halfez = 0.0f;
    float qa, qb, qc;

    // ----- normalizar acelerómetro (si es válido) -----
    float accMag = ax*ax + ay*ay + az*az;
    bool accValid = (accMag > 0.05f && accMag < 1.50f);//(accMag > 0.5f && accMag < 2.0f);
    if (accValid) {
        recipNorm = 1.0f / sqrtf(accMag);
        ax *= recipNorm; ay *= recipNorm; az *= recipNorm;

        // Vector estimado de la gravedad (body -> expected accel)
        halfvx = q1*q3 - q0*q2;
        halfvy = q0*q1 + q2*q3;
        halfvz = q0*q0 - 0.5f + q3*q3;

        // Error por acelerómetro (cross product)
        halfex = (ay*halfvz - az*halfvy);
        halfey = (az*halfvx - ax*halfvz);
        halfez = (ax*halfvy - ay*halfvx);
    }

    // ----- normalizar magnetómetro (si es válido) -----
    float magMag = mx*mx + my*my + mz*mz;
    bool magValid = (magMag > EEPS);
    if (magValid) {
        recipNorm = 1.0f / sqrtf(magMag);
        mx *= recipNorm; my *= recipNorm; mz *= recipNorm;

        // Estimación del campo magnético en body frame usando q
        float hx = mx*(q0*q0 + q1*q1 - q2*q2 - q3*q3) +
                   2.0f*(my*(q1*q2 - q0*q3) + mz*(q1*q3 + q0*q2));
        float hy = mx*(2.0f*(q1*q2 + q0*q3)) +
                   my*(q0*q0 - q1*q1 + q2*q2 - q3*q3) +
                   2.0f*mz*(q2*q3 - q0*q1);
        float hz = mx*(2.0f*(q1*q3 - q0*q2)) +
                   my*(2.0f*(q2*q3 + q0*q1)) +
                   mz*(q0*q0 - q1*q1 - q2*q2 + q3*q3);

        // Normalizar estimado (por si acaso)
        float magEstNorm = hx*hx + hy*hy + hz*hz;
        if (magEstNorm > EEPS) {
            float recip = 1.0f / sqrtf(magEstNorm);
            hx *= recip; hy *= recip; hz *= recip;

            // Error = measured_mag (mx,my,mz) x estimated_mag (hx,hy,hz)
            float mex = (my * hz - mz * hy);
            float mey = (mz * hx - mx * hz);
            float mez = (mx * hy - my * hx);

            // Añadir a error total
            halfex += mex;
            halfey += mey;
            halfez += mez;
        }
    }

    // Si no hay acc ni mag, halfex... quedan en 0 (solo integrar gyro)

    // ----- integral + proporcional correction (clamp integrator) -----
    if (f->twoKi > 0.0f) {
        f->integralFBx += f->twoKi * halfex * dt;
        f->integralFBy += f->twoKi * halfey * dt;
        f->integralFBz += f->twoKi * halfez * dt;

        // limitar integrador
        if (f->integralFBx >  INTEGRATOR_LIMIT) f->integralFBx =  INTEGRATOR_LIMIT;
        if (f->integralFBx < -INTEGRATOR_LIMIT) f->integralFBx = -INTEGRATOR_LIMIT;
        if (f->integralFBy >  INTEGRATOR_LIMIT) f->integralFBy =  INTEGRATOR_LIMIT;
        if (f->integralFBy < -INTEGRATOR_LIMIT) f->integralFBy = -INTEGRATOR_LIMIT;
        if (f->integralFBz >  INTEGRATOR_LIMIT) f->integralFBz =  INTEGRATOR_LIMIT;
        if (f->integralFBz < -INTEGRATOR_LIMIT) f->integralFBz = -INTEGRATOR_LIMIT;

        gx += f->integralFBx;
        gy += f->integralFBy;
        gz += f->integralFBz;
    }

    gx += f->twoKp * halfex;
    gy += f->twoKp * halfey;
    gz += f->twoKp * halfez;

    // ----- integrar cuaterniones -----
    gx *= (0.5f * dt);
    gy *= (0.5f * dt);
    gz *= (0.5f * dt);

    qa = q0; qb = q1; qc = q2;
    q0 += (-qb * gx - qc * gy - q3 * gz);
    q1 += ( qa * gx + qc * gz - q3 * gy);
    q2 += ( qa * gy - qb * gz + q3 * gx);
    q3 += ( qa * gz + qb * gy - qc * gx);

    // normalizar cuaterniones (comprobar no-zero)
    recipNorm = q0*q0 + q1*q1 + q2*q2 + q3*q3;
    if (recipNorm <= EEPS) {
        // Si ocurre algo raro, dejar estado anterior (o re-inicializar)
        return;
    }
    recipNorm = 1.0f / sqrtf(recipNorm);

    f->q0 = q0 * recipNorm;
    f->q1 = q1 * recipNorm;
    f->q2 = q2 * recipNorm;
    f->q3 = q3 * recipNorm;
}


void Mahony_UpdateAHRS(mahony_ahrs_t *f,
                       float gx, float gy, float gz,   // rad/s
                       float ax, float ay, float az,   // acelerómetro
                       float mx, float my, float mz,   // magnetómetro (MMC5603)
                       float dt)
{
    if (dt <= 0.0f) return;

    float recipNorm;
    float q0 = f->q0, q1 = f->q1, q2 = f->q2, q3 = f->q3;

    float halfex = 0.0f, halfey = 0.0f, halfez = 0.0f;
    float qa, qb, qc;

    /* ============================================================
       1) ACELERÓMETRO → GRAVEDAD
       ============================================================ */
    float accNorm = ax*ax + ay*ay + az*az;
    if (accNorm > 0.01f) {
        recipNorm = 1.0f / sqrtf(accNorm);
        ax *= recipNorm;
        ay *= recipNorm;
        az *= recipNorm;

        // gravedad estimada (body frame)
        float vx = 2.0f*(q1*q3 - q0*q2);
        float vy = 2.0f*(q0*q1 + q2*q3);
        float vz = q0*q0 - q1*q1 - q2*q2 + q3*q3;

        // error accel (producto cruzado)
        halfex += (ay*vz - az*vy);
        halfey += (az*vx - ax*vz);
        halfez += (ax*vy - ay*vx);
    }

    /* ============================================================
       2) MAGNETÓMETRO → YAW (MMC5603)
       ============================================================ */
    float magNorm = mx*mx + my*my + mz*mz;
    if (magNorm > 0.01f) {
        recipNorm = 1.0f / sqrtf(magNorm);
        mx *= recipNorm;
        my *= recipNorm;
        mz *= recipNorm;

        // Campo magnético estimado (Earth frame)
        float hx = 2.0f * ( mx*(0.5f - q2*q2 - q3*q3)
                          + my*(q1*q2 - q0*q3)
                          + mz*(q1*q3 + q0*q2) );

        float hy = 2.0f * ( mx*(q1*q2 + q0*q3)
                          + my*(0.5f - q1*q1 - q3*q3)
                          + mz*(q2*q3 - q0*q1) );

        float bx = sqrtf(hx*hx + hy*hy);
        float bz = 2.0f * ( mx*(q1*q3 - q0*q2)
                          + my*(q2*q3 + q0*q1)
                          + mz*(0.5f - q1*q1 - q2*q2) );

        // dirección esperada del campo magnético
        float wx = 2.0f*(bx*(0.5f - q2*q2 - q3*q3) + bz*(q1*q3 - q0*q2));
        float wy = 2.0f*(bx*(q1*q2 - q0*q3) + bz*(q0*q1 + q2*q3));
        float wz = 2.0f*(bx*(q0*q2 + q1*q3) + bz*(0.5f - q1*q1 - q2*q2));

        // error magnetómetro
        halfex += (my*wz - mz*wy);
        halfey += (mz*wx - mx*wz);
        halfez += (mx*wy - my*wx);
    }

    /* ============================================================
       3) INTEGRADOR + PROPORCIONAL
       ============================================================ */
    if (f->twoKi > 0.0f) {
        f->integralFBx += f->twoKi * halfex * dt;
        f->integralFBy += f->twoKi * halfey * dt;
        f->integralFBz += f->twoKi * halfez * dt;

        // anti-windup
        f->integralFBx = clamp(f->integralFBx, INTEGRATOR_LIMIT);
        f->integralFBy = clamp(f->integralFBy, INTEGRATOR_LIMIT);
        f->integralFBz = clamp(f->integralFBz, INTEGRATOR_LIMIT);

        gx += f->integralFBx;
        gy += f->integralFBy;
        gz += f->integralFBz;
    }

    gx += f->twoKp * halfex;
    gy += f->twoKp * halfey;
    gz += f->twoKp * halfez;

    /* ============================================================
       4) INTEGRACIÓN DE CUATERNIONES
       ============================================================ */
    gx *= (0.5f * dt);
    gy *= (0.5f * dt);
    gz *= (0.5f * dt);

    qa = q0; qb = q1; qc = q2;

    q0 += (-qb*gx - qc*gy - q3*gz);
    q1 += ( qa*gx + qc*gz - q3*gy);
    q2 += ( qa*gy - qb*gz + q3*gx);
    q3 += ( qa*gz + qb*gy - qc*gx);

    // normalizar
    recipNorm = 1.0f / sqrtf(q0*q0 + q1*q1 + q2*q2 + q3*q3);
    f->q0 = q0 * recipNorm;
    f->q1 = q1 * recipNorm;
    f->q2 = q2 * recipNorm;
    f->q3 = q3 * recipNorm;
}
