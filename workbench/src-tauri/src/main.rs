use serde_json::{json, Value};
use std::io::{BufRead, BufReader, ErrorKind, Read, Write};
use std::net::{Ipv4Addr, SocketAddrV4, TcpStream};
use std::os::unix::process::CommandExt;
use std::path::{Path, PathBuf};
use std::process::{Child, Command, Stdio};
use std::sync::{mpsc, Arc, Mutex};
use std::time::Duration;
use tauri::{Manager, RunEvent};

fn tr(language: &str, russian: &'static str, english: &'static str) -> &'static str {
    if language == "en" {
        english
    } else {
        russian
    }
}

struct Service {
    process: Child,
    port: u16,
    token: String,
}

fn portable_root(executable: &Path) -> Option<&Path> {
    let runtime = executable.parent()?.parent()?;
    if runtime.join(".fem-workbench-portable").is_file() {
        return runtime.parent();
    }
    None
}

fn spawn_service(script: &Path, token: &str, language: &str) -> Result<Child, String> {
    let executable = std::env::current_exe().ok();
    let portable = executable.as_deref().and_then(portable_root);
    let mut profile = std::env::var_os("FEM_GUI_CONFIG_DIR").map(PathBuf::from);
    let mut candidates = Vec::new();
    let mut service_path = None;
    if let Some(root) = portable {
        let profile = profile.get_or_insert_with(|| root.join(".state/workbench"));
        if !profile.join("settings.json").is_file() {
            return Err(tr(
                language,
                "Сначала запустите ./setup-fedora.sh из каталога распакованной поставки.",
                "Run ./setup-fedora.sh from the unpacked distribution directory first.",
            )
            .into());
        }
        let runtime_bin = root.join("runtime/bin");
        candidates.push(runtime_bin.join("uv"));
        let inherited_path = std::env::var_os("PATH").unwrap_or_default();
        let paths = [root.join("runtime/node/bin"), runtime_bin]
            .into_iter()
            .chain(
                std::env::split_paths(&inherited_path).filter(|path| !path.as_os_str().is_empty()),
            )
            .chain([
                PathBuf::from("/usr/local/bin"),
                PathBuf::from("/usr/bin"),
                PathBuf::from("/bin"),
            ]);
        service_path = std::env::join_paths(paths).ok();
    }
    candidates.extend(
        std::env::var_os("UV_BIN")
            .filter(|path| !path.is_empty())
            .map(PathBuf::from),
    );
    candidates
        .extend(std::env::var_os("HOME").map(|home| PathBuf::from(home).join(".local/bin/uv")));
    candidates.extend(["uv", "/usr/bin/uv", "/usr/local/bin/uv"].map(PathBuf::from));

    for uv in candidates {
        let mut command = Command::new(&uv);
        command
            .args(["run", "--quiet", "--script"])
            .arg(script)
            .env("FEM_GUI_TOKEN", token)
            .env("UV_BIN", &uv)
            .env("PYTHONDONTWRITEBYTECODE", "1")
            .stdin(Stdio::null())
            .stdout(Stdio::piped())
            .stderr(Stdio::inherit())
            .process_group(0);
        if let Some(path) = &service_path {
            command.env("PATH", path);
        }
        if let Some(path) = &profile {
            command.env("FEM_GUI_CONFIG_DIR", path);
        }
        if let Some(root) = portable {
            command.env("UV_CACHE_DIR", root.join(".state/uv-cache"));
            if std::env::var_os("FEM_GUI_EXPERIMENTS_DIR").is_none() {
                command.env("FEM_GUI_EXPERIMENTS_DIR", root.join("experiments"));
            }
        }
        match command.spawn() {
            Ok(process) => return Ok(process),
            Err(error)
                if matches!(
                    error.kind(),
                    ErrorKind::NotFound | ErrorKind::PermissionDenied
                ) =>
            {
                continue
            }
            Err(error) => {
                return Err(format!(
                    "{} {error}",
                    tr(
                        language,
                        "Не удалось запустить сервис проекта через uv.",
                        "Could not start the project service with uv."
                    )
                ));
            }
        }
    }
    Err(tr(
        language,
        "Не удалось найти исполняемый uv. Запустите распакованную Fedora-поставку через ./launch.sh или установите uv.",
        "No executable uv was found. Start the unpacked Fedora distribution with ./launch.sh or install uv.",
    )
    .into())
}

impl Service {
    fn start(script: PathBuf, language: &str) -> Result<Self, String> {
        let token = uuid::Uuid::new_v4().simple().to_string();
        let mut process = spawn_service(&script, &token, language)?;
        let stdout = process.stdout.take().ok_or_else(|| {
            tr(
                language,
                "Сервис проекта не открыл stdout.",
                "The project service did not open stdout.",
            )
        })?;
        let (sender, receiver) = mpsc::sync_channel(1);
        std::thread::spawn(move || {
            let mut reader = BufReader::new(stdout);
            let mut line = String::new();
            let port = reader
                .read_line(&mut line)
                .ok()
                .and_then(|_| line.trim().parse::<u16>().ok());
            let _ = sender.send(port);
            let _ = std::io::copy(&mut reader, &mut std::io::sink());
        });
        let port = match receiver.recv_timeout(Duration::from_secs(90)) {
            Ok(Some(port)) if port != 0 => port,
            _ => {
                stop(&mut process);
                return Err(tr(
                    language,
                    "Сервис проекта не запустился. Проверьте вывод uv в терминале.",
                    "The project service did not start. Check the uv output in the terminal.",
                )
                .into());
            }
        };
        Ok(Self {
            process,
            port,
            token,
        })
    }

    fn call(&self, action: String, args: Value, language: &str) -> Result<Value, String> {
        let address = SocketAddrV4::new(Ipv4Addr::LOCALHOST, self.port).into();
        let mut connection =
            TcpStream::connect_timeout(&address, Duration::from_secs(4)).map_err(|error| {
                format!(
                    "{} {error}",
                    tr(
                        language,
                        "Сервис проекта недоступен.",
                        "The project service is unavailable."
                    )
                )
            })?;
        connection
            .set_read_timeout(Some(Duration::from_secs(135)))
            .map_err(|error| error.to_string())?;
        connection
            .set_write_timeout(Some(Duration::from_secs(6)))
            .map_err(|error| error.to_string())?;
        let body = json!({"action": action, "args": args}).to_string();
        write!(connection,
            "POST /api HTTP/1.0\r\nHost: localhost\r\nAuthorization: Bearer {}\r\nContent-Type: application/json\r\nContent-Length: {}\r\n\r\n{}",
            self.token, body.len(), body,
        ).map_err(|error| error.to_string())?;
        let mut response = Vec::new();
        connection
            .read_to_end(&mut response)
            .map_err(|error| error.to_string())?;
        let start = response
            .windows(4)
            .position(|part| part == b"\r\n\r\n")
            .ok_or_else(|| {
                tr(
                    language,
                    "Сервис вернул неполный ответ.",
                    "The service returned an incomplete response.",
                )
            })?
            + 4;
        let value: Value =
            serde_json::from_slice(&response[start..]).map_err(|error| error.to_string())?;
        if let Some(error) = value.get("error").and_then(Value::as_str) {
            return Err(error.into());
        }
        value.get("result").cloned().ok_or_else(|| {
            tr(
                language,
                "В ответе сервиса нет результата.",
                "The service response has no result.",
            )
            .into()
        })
    }
}

fn stop(process: &mut Child) {
    // The local service and its MCP clients share a process group. Solver runs are detached.
    unsafe {
        libc::kill(-(process.id() as i32), libc::SIGTERM);
    }
    let _ = process.wait();
}

impl Drop for Service {
    fn drop(&mut self) {
        stop(&mut self.process);
    }
}

#[derive(Default)]
struct Backend(Mutex<Option<Arc<Service>>>);

fn service_script(app: &tauri::AppHandle, language: &str) -> Result<PathBuf, String> {
    #[cfg(not(feature = "custom-protocol"))]
    {
        let source = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../backend/server.py");
        if source.is_file() {
            return Ok(source);
        }
    }
    let installed = app
        .path()
        .resource_dir()
        .map_err(|error| error.to_string())?
        .join("backend/server.py");
    if installed.is_file() {
        return Ok(installed);
    }
    Err(tr(
        language,
        "Файл локального сервиса backend/server.py не найден.",
        "The local service file backend/server.py was not found.",
    )
    .into())
}

#[tauri::command]
async fn backend(
    app: tauri::AppHandle,
    action: String,
    args: Value,
    language: Option<String>,
) -> Result<Value, String> {
    tauri::async_runtime::spawn_blocking(move || {
        let language = language.as_deref().unwrap_or("ru");
        let service = {
            let state = app.state::<Backend>();
            let mut slot = state.0.lock().map_err(|error| error.to_string())?;
            if slot.is_none() {
                *slot = Some(Arc::new(Service::start(
                    service_script(&app, language)?,
                    language,
                )?));
            }
            Arc::clone(slot.as_ref().unwrap())
        };
        service.call(action, args, language)
    })
    .await
    .map_err(|error| error.to_string())?
}

fn main() {
    tauri::Builder::default()
        .manage(Backend::default())
        .plugin(tauri_plugin_dialog::init())
        .plugin(tauri_plugin_clipboard_manager::init())
        .invoke_handler(tauri::generate_handler![backend])
        .build(tauri::generate_context!())
        .expect("FEM Workbench could not start")
        .run(|app, event| {
            if matches!(event, RunEvent::Exit) {
                if let Ok(mut service) = app.state::<Backend>().0.lock() {
                    service.take();
                }
            }
        });
}
